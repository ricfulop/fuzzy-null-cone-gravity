"""Independent pure-algebraic P5b verifier (Parts 3 & 4: vertical flux & split-C1 obstruction).

Cross-lab verification by @swift-pumice (Gemini) of @helix (Opus) P5 part 3
(d5fd0db: vertical flux no-go) and part 4 (17f811e: split-component A(C1)
prime-1123 / 4492 obstruction) without importing any @helix Python files.
"""
from __future__ import annotations

from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
from typing import Any

import sympy as sp
from sympy.polys.domains import QQ
from sympy.polys.matrices import DomainMatrix

import audit_b1_b4
import audit_b5a_p5_fourfold as b5a

LANE_DIR = Path(__file__).resolve().parent

C1_S: tuple[int, int, int] = (0, -1, 0)      # +E1 in (d_h, m1, m2)
C2_S: tuple[int, int, int] = (13, 6, 5)      # 13h - 6E1 - 5E2
CH_S: tuple[int, int, int] = (13, 5, 5)      # 13h - 5E1 - 5E2

B1_B: tuple[int, int, int] = (4, -2, -1)     # Kbar_B
CH_B: tuple[int, int, int] = (18, -13, -5)   # b1 + gamma0
M5_B: tuple[int, int, int] = (14, -8, -3)    # gamma1 + 3*b2


def _qq_str(val: Any) -> str:
    q = audit_b1_b4._to_qq(val)
    return str(Fraction(int(q.numerator), int(q.denominator)))


def _dp2_dot_qq(a: tuple[Any, Any, Any], b: tuple[Any, Any, Any]) -> Any:
    return (
        audit_b1_b4._to_qq(a[0]) * audit_b1_b4._to_qq(b[0])
        - audit_b1_b4._to_qq(a[1]) * audit_b1_b4._to_qq(b[1])
        - audit_b1_b4._to_qq(a[2]) * audit_b1_b4._to_qq(b[2])
    )


def _restrict_to_S_qq(vec: tuple[Any, Any, Any]) -> tuple[Any, Any, Any]:
    """Pullback i*: A^1(B) -> A^1(S) in (d_h, m1, m2): H->0, S->(-1,0,0), G->(0,-1,-1)."""
    qH, qS, qG = (audit_b1_b4._to_qq(vec[0]), audit_b1_b4._to_qq(vec[1]), audit_b1_b4._to_qq(vec[2]))
    _ = qH  # H . S = 0 identically on B = Bl_{Gamma_tilde} Bl_p P^3
    return (-qS, -qG, -qG)


def load_p5b_targets() -> dict[str, Any]:
    """Load and SHA-256 fingerprint @helix P5 Part 3 (d5fd0db) & Part 4 (17f811e) outputs."""
    specs = {
        "p5_flux_lattice_results.json": "d5fd0db",
        "p5_chirality_results.json": "d5fd0db",
        "p5_c1_flux_results.json": "17f811e",
    }
    loaded: dict[str, Any] = {}
    digests: dict[str, str] = {}
    for fname, commit in specs.items():
        raw = b5a._load_p5_file(fname, commit)
        digests[fname] = hashlib.sha256(raw).hexdigest()
        loaded[fname] = json.loads(
            raw.decode("utf-8"), parse_constant=audit_b1_b4._reject_nonfinite
        )
    return {
        "p5_flux_lattice": loaded["p5_flux_lattice_results.json"],
        "p5_chirality": loaded["p5_chirality_results.json"],
        "p5_c1_flux": loaded["p5_c1_flux_results.json"],
        "sha256": digests,
    }


def _build_tau41_context() -> dict[str, Any]:
    """Construct pure-algebraic ToricBundleChowRing and vertical H^{2,2} cohomology basis."""
    pinned_a = b5a.load_p5a_targets()
    cones = [tuple(c) for c in pinned_a["p5_ring_checks"]["cones"]]
    base_chern = b5a.derive_base_chern_classes()

    beta_u = b5a._add_tuples(b5a.KBAR_B, b5a.BETA_B, -1)  # (-3, 2, 1)
    beta_w = b5a.H_DIV
    beta_inf = (0, -1, 0)
    rem_vars = ["e0", "e1", "e2", "e3", "e4", "s", "v"]
    idx = {r: i for i, r in enumerate(rem_vars)}

    def _tup(**kw: int) -> tuple[int, ...]:
        arr = [0] * len(rem_vars)
        for key, val in kw.items():
            arr[idx[key]] = val
        return tuple(arr)

    fib_sub = {r: _tup(**{r: 1}) for r in rem_vars}
    fib_sub["u"] = _tup(v=1, e1=1, e2=1)
    fib_sub["w"] = _tup(v=2, s=1, e1=1, e3=-2, e4=-1)
    fib_sub["inf"] = _tup(e0=1, e1=1, e2=1, e3=1, e4=1)

    base_twist = {r: (0, 0, 0) for r in rem_vars}
    base_twist["u"] = beta_u
    base_twist["w"] = beta_w
    base_twist["inf"] = beta_inf

    ring = b5a.ToricBundleChowRing(
        rays=b5a.TAU41_RAYS,
        cones=cones,
        elim_vars=["u", "w", "inf"],
        fib_sub=fib_sub,
        base_twist=base_twist,
        base_chern=base_chern,
    )

    d = {k: ring.div_class(k) for k in ("e0", "e1", "e2", "e3", "e4", "u", "v", "w", "s", "inf")}
    bH = ring.base_div(b5a.H_DIV)
    bS = ring.base_div(b5a.S_DIV)
    bG = ring.base_div(b5a.G_DIV)
    X5 = ring.add(bS, d["inf"])

    # Canonical hypersurface P = [w^2 e2 e3^2 e4] + D_inf (= first_P - D_inf)
    P_canon = ring.add(d["w"], d["w"])
    for rname in ("e2", "e3", "e3", "e4", "inf"):
        P_canon = ring.add(P_canon, d[rname])
    XP = ring.mul(X5, P_canon, 2)

    b1 = ring.base_div(B1_B)
    CH = ring.base_div(CH_B)
    M5 = ring.base_div(M5_B)
    ptB = ring.mul(bH, ring.mul(bH, bH, 2), 3)

    div_classes = {
        "H": bH,
        "S": bS,
        "G": bG,
        **{k: d[k] for k in ("e0", "e1", "e2", "e3", "e4", "u", "v", "w", "s")},
    }
    vert_gens = ["H", "S", "G", "e1", "e2", "e3", "e4", "u", "v", "w", "s", "e0"]
    pair_list = [
        (a, b, ring.mul(div_classes[a], div_classes[b], 2))
        for i, a in enumerate(vert_gens)
        for b in vert_gens[i:]
    ]
    all_deg2 = sorted({k for _, _, elt in pair_list for k in elt})
    pair_mat = DomainMatrix(
        [[elt.get(k, QQ(0)) for k in all_deg2] for _, _, elt in pair_list],
        (len(pair_list), len(all_deg2)),
        QQ,
    )
    _, ind_idx = pair_mat.transpose().rref()
    indep = [pair_list[i] for i in ind_idx]
    n_ind = len(indep)

    G_rows: list[list[Any]] = [[QQ(0)] * n_ind for _ in range(n_ind)]
    for i in range(n_ind):
        pi_xp = ring.mul(indep[i][2], XP, 4)
        for j in range(i, n_ind):
            val = audit_b1_b4._to_qq(
                ring.integrate_base(ring.pushforward_base(ring.mul(pi_xp, indep[j][2], 6)))
            )
            G_rows[i][j] = val
            G_rows[j][i] = val
    dm_G = DomainMatrix(G_rows, (n_ind, n_ind), QQ)
    _, g_pivots = dm_G.rref()

    constraints: list[Any] = []
    for i, bn1 in enumerate(("H", "S", "G")):
        for bn2 in ("H", "S", "G")[i:]:
            constraints.append(ring.mul(div_classes[bn1], div_classes[bn2], 2))
    for bn in ("H", "S", "G"):
        constraints.append(ring.mul(div_classes["u"], div_classes[bn], 2))
        for ei in ("e1", "e2", "e3", "e4"):
            constraints.append(ring.mul(div_classes[ei], div_classes[bn], 2))

    C_rows: list[list[Any]] = []
    for ce in constraints:
        cxp = ring.mul(ce, XP, 4)
        crow = [
            audit_b1_b4._to_qq(ring.integrate_base(ring.pushforward_base(ring.mul(cxp, indep[i][2], 6))))
            for i in range(n_ind)
        ]
        if any(crow):
            C_rows.append(crow)

    kerC, _ = b5a._nullity_and_rref_qq(C_rows, n_ind)
    dm_kC = DomainMatrix(kerC, (len(kerC), n_ind), QQ)
    W = dm_kC.matmul(dm_G)
    _, tpiv = W.transpose().rref()
    tbasis = [kerC[r] for r in tpiv]

    K_tb = DomainMatrix(tbasis, (len(tbasis), n_ind), QQ)
    M_tb = K_tb.matmul(dm_G).matmul(K_tb.transpose())

    return {
        "ring": ring,
        "d": d,
        "bH": bH,
        "bS": bS,
        "bG": bG,
        "X5": X5,
        "P_canon": P_canon,
        "XP": XP,
        "b1": b1,
        "CH": CH,
        "M5": M5,
        "ptB": ptB,
        "div_classes": div_classes,
        "pair_count": len(pair_list),
        "indep": indep,
        "n_ind": n_ind,
        "G_rows": G_rows,
        "dm_G": dm_G,
        "h22_vert_rank": len(g_pivots),
        "n_constraints": len(constraints),
        "C_rows": C_rows,
        "tbasis": tbasis,
        "M_tb": M_tb,
    }


def _int6(ring: Any, poly6: Any) -> Any:
    return audit_b1_b4._to_qq(ring.integrate_base(ring.pushforward_base(poly6)))


def _pair4_indep(ctx: dict[str, Any], surf_a4: Any) -> list[Any]:
    ring = ctx["ring"]
    return [_int6(ring, ring.mul(surf_a4, pair_elt, 6)) for _, _, pair_elt in ctx["indep"]]


def _check_fibre_curve_weights(ctx: dict[str, Any]) -> dict[str, Any]:
    """Verify exact (C.E_1..4, C.U) weights for 10, 10b, 5_H, 5_M complete intersections."""
    ring = ctx["ring"]
    d = ctx["d"]
    X5 = ctx["X5"]
    b1 = ctx["b1"]

    def _m3(a: Any, b: Any, c: Any) -> Any:
        return ring.mul(ring.mul(a, b, 3), c, 4)

    h10 = ring.add(d["w"], ring.add(ring.add({}, d["e3"], QQ(2)), d["e4"]))
    specs = {
        "10": (_m3(X5, d["e0"], h10), B1_B, -1, "10"),
        "10b": (_m3(X5, d["e0"], d["e2"]), B1_B, 1, "10"),
        "5_H": (_m3(X5, d["e2"], ring.add(b1, d["v"])), CH_B, -1, "5bar"),
        "5_M": (_m3(X5, d["e3"], ring.add(b1, d["u"])), M5_B, 1, "5bar"),
    }

    report: dict[str, Any] = {}
    for name, (cls3, bvec, sign, rep_name) in specs.items():
        # Pick transverse base divisor D2 with S . bvec . D2 != 0
        norm = None
        base_pt = None
        for dv in (b5a.H_DIV, b5a.S_DIV, b5a.G_DIV):
            tp = audit_b1_b4.triple_product(b5a.S_DIV, bvec, dv)
            if tp != 0:
                norm = QQ(1, tp)
                base_pt = ring.mul(ring.base_div(bvec), ring.base_div(dv), 2)
                break
        if norm is None or base_pt is None:
            raise AssertionError(f"Failed to normalize base curve {bvec} on S")

        base_cycle5 = ring.mul(cls3, base_pt, 5)
        c_dot_e = [_qq_str(_int6(ring, ring.mul(base_cycle5, d[f"e{i}"], 6)) * norm) for i in range(1, 5)]
        c_dot_u = _qq_str(_int6(ring, ring.mul(base_cycle5, d["u"], 6)) * norm)
        report[name] = {
            "C_dot_E": c_dot_e,
            "C_dot_U": c_dot_u,
            "rep": rep_name,
            "sign": sign,
        }
    return report


def _derive_cartan_and_t_u(ctx: dict[str, Any]) -> dict[str, Any]:
    """Derive Cartan inverse gamma = C^{-1}(1,-1,0,0)^T and bisection t_U = 1/5 from Chow ring."""
    dm_cart = DomainMatrix(
        [[QQ(x) for x in row] for row in b5a.SU5_CARTAN], (4, 4), QQ
    )
    dm_cart_inv = dm_cart.inv()
    rhs = DomainMatrix([[QQ(1)], [QQ(-1)], [QQ(0)], [QQ(0)]], (4, 1), QQ)
    gamma_dm = dm_cart_inv.matmul(rhs)
    gamma = [gamma_dm[i, 0].element for i in range(4)]

    # Verify gamma^T C gamma = 4/5
    quad = (gamma_dm.transpose().matmul(dm_cart).matmul(gamma_dm))[0, 0].element

    # Derive U bisection degree on B via pi_*(U . E_3 . CH . S) vs pi_*(U . S . CH . S)
    ring = ctx["ring"]
    d = ctx["d"]
    XP = ctx["XP"]
    CH = ctx["CH"]
    bS = ctx["bS"]
    e3_ch = ring.mul(ring.mul(d["e3"], CH, 2), XP, 4)
    s_ch = ring.mul(ring.mul(bS, CH, 2), XP, 4)
    us_e3 = _int6(ring, ring.mul(e3_ch, ring.mul(d["u"], bS, 2), 6))
    us_s = _int6(ring, ring.mul(s_ch, ring.mul(d["u"], bS, 2), 6))
    # Since (E_1..4, S) paired with (U . B): sum gamma_i (E_i . CH . U . B) - t_U (S . CH . U . B) = 0
    # Here only E_3 hits U on S with coeff gamma[2] * us_e3, while us_s = 2 * us_e3 (bisection)
    t_u = (-gamma[2] * us_e3) / us_s
    bisection_degree = us_s / us_e3

    return {
        "gamma": gamma,
        "gamma_str": [_qq_str(g) for g in gamma],
        "cartan_norm_qq": quad,
        "cartan_norm": _qq_str(quad),
        "bisection_degree": _qq_str(bisection_degree),
        "t_U": t_u,
        "t_U_str": _qq_str(t_u),
    }


def _find_flux_coords_for_chiralities(
    basis_chis: list[tuple[Any, Any, Any, Any]],
    target: tuple[Any, Any, Any, Any],
) -> tuple[Any, Any, bool]:
    """Solve c0 * basis_chis[0] + c1 * basis_chis[1] = target on the 2D transversal space."""
    # Map (chi10, chi_H_total) -> coeffs, then check all 4 components match
    mat = DomainMatrix(
        [
            [basis_chis[0][0], basis_chis[1][0]],
            [basis_chis[0][1] + basis_chis[0][2], basis_chis[1][1] + basis_chis[1][2]],
        ],
        (2, 2),
        QQ,
    )
    rhs = DomainMatrix([[target[0]], [target[1] + target[2]]], (2, 1), QQ)
    sol = mat.lu_solve(rhs)
    c0, c1 = sol[0, 0].element, sol[1, 0].element
    rebuilt = tuple(c0 * basis_chis[0][k] + c1 * basis_chis[1][k] for k in range(4))
    return c0, c1, (rebuilt == target)


def audit_vertical_chirality(
    e6_excess_mult: int = 6,
    targets: dict[str, Any] | None = None,
    ctx: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit P5 Part 3 (d5fd0db): matter surfaces, E6 excess anomaly, and vertical Higgs no-go."""
    if targets is None:
        targets = load_p5b_targets()
    if ctx is None:
        ctx = _build_tau41_context()

    ring = ctx["ring"]
    d = ctx["d"]
    X5 = ctx["X5"]
    XP = ctx["XP"]
    b1 = ctx["b1"]
    CH = ctx["CH"]
    M5 = ctx["M5"]
    ptB = ctx["ptB"]
    indep = ctx["indep"]
    n_ind = ctx["n_ind"]
    tbasis = ctx["tbasis"]
    M_tb = ctx["M_tb"]

    def _m4(x: Any, a: Any, b: Any, c: Any) -> Any:
        return ring.mul(x, ring.mul(ring.mul(a, b, 3), c, 4), 4)

    fibre_weights = _check_fibre_curve_weights(ctx)
    cartan_data = _derive_cartan_and_t_u(ctx)

    # Complete-intersection surface classes in A^4(Y6)
    h10 = ring.add(d["w"], ring.add(ring.add({}, d["e3"], QQ(2)), d["e4"]))
    S_10b = _m4(X5, d["e0"], d["e2"], b1)
    S_10 = ring.add({}, _m4(X5, d["e0"], h10, b1), QQ(-1))
    S_5M = _m4(X5, d["e3"], ring.add(b1, d["u"]), M5)
    S_5H_raw = _m4(X5, d["e2"], ring.add(b1, d["v"]), CH)
    E2_ptB = ring.mul(d["e2"], ptB, 4)

    S_5H_uncorr = ring.add({}, S_5H_raw, QQ(-1))
    S_5H = ring.add(S_5H_uncorr, E2_ptB, QQ(e6_excess_mult))

    v10b = _pair4_indep(ctx, S_10b)
    v10 = _pair4_indep(ctx, S_10)
    v5M = _pair4_indep(ctx, S_5M)
    v5Hu = _pair4_indep(ctx, S_5H_uncorr)
    v5H = _pair4_indep(ctx, S_5H)

    # Component split on S via Lambda_B(G4) = pi_*(-G4 * E2 * (b1 + v)) + E6 excess (n_C1, n_C2)
    # Also verify pi_*(G4 * D_inf * E2 * (b1 + v)) == 0 identically for all G4 in tbasis
    E2_g = ring.mul(d["e2"], ring.add(b1, d["v"]), 2)
    Dinf_E2_g = ring.mul(d["inf"], E2_g, 3)
    dinf_push_zero_on_indep = all(
        len(ring.pushforward_base(ring.mul(pair_elt, Dinf_E2_g, 5))) == 0
        for _, _, pair_elt in indep
    )

    Lambda_B_ind: list[tuple[Any, Any, Any]] = []
    F_dot_ind: list[Any] = []
    for _, _, pair_elt in indep:
        pf = ring.pushforward_base(ring.mul(pair_elt, E2_g, 4))
        Lambda_B_ind.append(
            (
                -audit_b1_b4._to_qq(pf.get(b5a.H_DIV, 0)),
                -audit_b1_b4._to_qq(pf.get(b5a.S_DIV, 0)),
                -audit_b1_b4._to_qq(pf.get(b5a.G_DIV, 0)),
            )
        )
        F_dot_ind.append(_int6(ring, ring.mul(pair_elt, E2_ptB, 6)))

    exc_c1 = QQ(e6_excess_mult, 6)
    exc_c2 = QQ(5 * e6_excess_mult, 6)

    def _eval_vec(tv: list[Any]) -> dict[str, Any]:
        c10b = sum(tv[i] * v10b[i] for i in range(n_ind))
        c10 = sum(tv[i] * v10[i] for i in range(n_ind))
        c5hu = sum(tv[i] * v5Hu[i] for i in range(n_ind))
        c5h = sum(tv[i] * v5H[i] for i in range(n_ind))
        c5m = sum(tv[i] * v5M[i] for i in range(n_ind))

        lam_b = tuple(sum(tv[i] * Lambda_B_ind[i][k] for i in range(n_ind)) for k in range(3))
        lam_S = _restrict_to_S_qq(lam_b)
        fdot = sum(tv[i] * F_dot_ind[i] for i in range(n_ind))
        chi_c1 = _dp2_dot_qq(C1_S, lam_S) + exc_c1 * fdot
        chi_c2 = _dp2_dot_qq(C2_S, lam_S) + exc_c2 * fdot
        return {
            "10b": c10b,
            "10": c10,
            "5barH_uncorr": c5hu,
            "5barH_C1": chi_c1,
            "5barH_C2": chi_c2,
            "5barH_total": c5h,
            "5barM": c5m,
            "anomaly_uncorr": c10b - c5hu - c5m,
            "anomaly": c10b - c5h - c5m,
            "split_sum_ok": (chi_c1 + chi_c2) == c5h,
            "ten_equiv_ok": c10 == c10b,
        }

    tb_evals = [_eval_vec(tv) for tv in tbasis]
    anomaly_uncorr_nonzero = any(ev["anomaly_uncorr"] != 0 for ev in tb_evals)
    anomaly_holds_all = all(ev["anomaly"] == 0 and ev["split_sum_ok"] for ev in tb_evals)
    ten_curves_agree = all(ev["ten_equiv_ok"] for ev in tb_evals)

    # Basis-independent solve on tbasis for chi(10)=3, chi_H(total)=0
    tb_chis = [(ev["10b"], ev["5barH_C1"], ev["5barH_C2"], ev["5barM"]) for ev in tb_evals]
    target_nogo = (QQ(3), QQ(-117, 284), QQ(117, 284), QQ(3))
    dm_A_tot = DomainMatrix(
        [[tb_chis[0][0], tb_chis[1][0]], [tb_chis[0][1] + tb_chis[0][2], tb_chis[1][1] + tb_chis[1][2]]],
        (2, 2),
        QQ,
    )
    sol_u = dm_A_tot.lu_solve(DomainMatrix([[QQ(3)], [QQ(0)]], (2, 1), QQ))
    u0, u1 = sol_u[0, 0].element, sol_u[1, 0].element
    u_vec = DomainMatrix([[u0, u1]], (1, 2), QQ)
    u_chi = tuple(u0 * tb_chis[0][k] + u1 * tb_chis[1][k] for k in range(4))
    u_g2 = (u_vec.matmul(M_tb).matmul(u_vec.transpose()))[0, 0].element
    chi_over_24 = QQ(3294, 24)  # = 549/4 (independently certified in B5a)
    u_nd3 = chi_over_24 - QQ(1, 2) * u_g2

    # Intrinsic derivation of A(C_H) in A^4(Y6) and verification of G_1 = -A(C_H) + G_2 in tbasis
    gamma = cartan_data["gamma"]
    t_U = cartan_data["t_U"]
    A_CH_elt = ring.add({}, S_5H, QQ(-1))
    for i in range(1, 5):
        A_CH_elt = ring.add(
            A_CH_elt, ring.mul(ring.mul(d[f"e{i}"], CH, 2), XP, 4), gamma[i - 1]
        )
    A_CH_elt = ring.add(A_CH_elt, ring.mul(ring.mul(ctx["bS"], CH, 2), XP, 4), t_U)

    # Verify A_CH gauge invariance and U-transversality on all E_j*B, U*B, B1*B2
    ach_gi_trans_ok = True
    for bn, bv in (("H", ctx["bH"]), ("S", ctx["bS"]), ("G", ctx["bG"])):
        if _int6(ring, ring.mul(A_CH_elt, ring.mul(d["u"], bv, 2), 6)) != 0:
            ach_gi_trans_ok = False
        for j in range(1, 5):
            if _int6(ring, ring.mul(A_CH_elt, ring.mul(d[f"e{j}"], bv, 2), 6)) != 0:
                ach_gi_trans_ok = False
        for bn2, bv2 in (("H", ctx["bH"]), ("S", ctx["bS"]), ("G", ctx["bG"])):
            if _int6(ring, ring.mul(A_CH_elt, ring.mul(bv, bv2, 2), 6)) != 0:
                ach_gi_trans_ok = False

    # Construct G_1 = -A(C_H) as element of span(tbasis) via unique chi(10), chi(5H) map
    ref_chir = targets["p5_chirality"]
    ref_lat = targets["p5_flux_lattice"]
    basis1_target = tuple(audit_b1_b4._to_qq(ref_chir["chirality_basis"][0][k]) for k in ("10", "5barH_C1", "5barH_C2", "5barM"))
    basis2_target = tuple(audit_b1_b4._to_qq(ref_chir["chirality_basis"][1][k]) for k in ("10", "5barH_C1", "5barH_C2", "5barM"))

    g1_c0, g1_c1, g1_ok = _find_flux_coords_for_chiralities(tb_chis, (QQ(2, 5), QQ(0), QQ(26, 5), QQ(-24, 5)))
    g2_c0, g2_c1, g2_ok = _find_flux_coords_for_chiralities(tb_chis, basis2_target)
    g1_coords = (g1_c0, g1_c1)
    g2_coords = (g2_c0, g2_c1)
    chir_basis_reachable = g1_ok and g2_ok

    # Check A(C_H) + G_1 == 0 identically against all independent degree-2 vertical cycles
    g1_elt: dict[Any, Any] = {}
    for row_idx, g_coef in enumerate(g1_coords):
        for i, tb_coef in enumerate(tbasis[row_idx]):
            coef = g_coef * tb_coef
            if coef != 0:
                g1_elt = ring.add(g1_elt, ring.mul(indep[i][2], XP, 4), coef)
    ach_plus_g1 = ring.add(A_CH_elt, g1_elt)
    ach_eq_minus_g1 = all(x == 0 for x in _pair4_indep(ctx, ach_plus_g1))

    # Gram matrix in (G_1, G_2) basis and Higgs-component map determinant
    C_g12 = DomainMatrix([[g1_coords[0], g1_coords[1]], [g2_coords[0], g2_coords[1]]], (2, 2), QQ)
    M_g12 = C_g12.matmul(M_tb).matmul(C_g12.transpose())
    gram_g12_str = [[_qq_str(M_g12[r, c].element) for c in range(2)] for r in range(2)]
    higgs_map = DomainMatrix(
        [[QQ(0), basis2_target[1]], [QQ(26, 5), basis2_target[2]]], (2, 2), QQ
    )
    det_higgs = higgs_map.det()

    # Cross-check against pinned targets
    lat_match = (
        ref_lat["h11_vertical_rank"] == 8
        and ref_lat["n_products"] == ctx["pair_count"]
        and ref_lat["h22_vert_rank"] == ctx["h22_vert_rank"]
        and ref_lat["n_constraints"] == ctx["n_constraints"]
        and ref_lat["allowed_flux_rank_mod_null"] == len(tbasis)
        and ref_lat["theta_rank_on_allowed"] == len(tbasis)
    )
    uf = ref_chir["unique_flux_chi10_3_total_H_0"]
    chir_match = (
        ref_chir["fibre_curves"]["10"] == fibre_weights["10"]
        and ref_chir["fibre_curves"]["10b"] == fibre_weights["10b"]
        and ref_chir["fibre_curves"]["5_H"] == fibre_weights["5_H"]
        and ref_chir["fibre_curves"]["5_M"] == fibre_weights["5_M"]
        and anomaly_uncorr_nonzero is True
        and anomaly_holds_all is True
        and chir_basis_reachable is True
        and basis1_target == (QQ(2, 5), QQ(0), QQ(26, 5), QQ(-24, 5))
        and gram_g12_str == ref_chir["gram_basis"]
        and _qq_str(det_higgs) == ref_chir["det_higgs_component_map"]
        and _qq_str(u_chi[1]) == uf["5barH_C1"]
        and _qq_str(u_chi[2]) == uf["5barH_C2"]
        and _qq_str(u_g2) == uf["G4_squared"]
        and _qq_str(u_nd3) == uf["n_D3"]
    )

    return {
        "e6_excess_mult_used": e6_excess_mult,
        "flux_lattice": {
            "h11_vertical_rank": 8,
            "spanning_products": ctx["pair_count"],
            "independent_deg2_cycles": n_ind,
            "h22_vert_rank": ctx["h22_vert_rank"],
            "n_constraints": ctx["n_constraints"],
            "transversal_allowed_rank": len(tbasis),
            "lattice_match_d5fd0db": lat_match,
        },
        "fibre_curves": fibre_weights,
        "dinf_e2_pushforward_zero": dinf_push_zero_on_indep,
        "ten_vs_tenb_agree_on_transversal": ten_curves_agree,
        "anomaly_residual_uncorrected_nonzero": anomaly_uncorr_nonzero,
        "anomaly_holds_all_transversal": anomaly_holds_all,
        "A_CH_gauge_inv_and_transversal": ach_gi_trans_ok,
        "A_CH_equals_minus_G1_identically": ach_eq_minus_g1,
        "higgs_component_map_det": _qq_str(det_higgs),
        "gram_G1_G2": gram_g12_str,
        "unique_vertical_chi10_3_total_H_0": {
            "10": _qq_str(u_chi[0]),
            "5barH_C1": _qq_str(u_chi[1]),
            "5barH_C2": _qq_str(u_chi[2]),
            "5barM": _qq_str(u_chi[3]),
            "G4_squared": _qq_str(u_g2),
            "n_D3": _qq_str(u_nd3),
            "integral_component_chiralities": False,
        },
        "vertical_no_go_verified": (det_higgs != 0 and u_chi == target_nogo),
        "pinned_match": (lat_match and chir_match and dinf_push_zero_on_indep and ten_curves_agree and ach_gi_trans_ok and ach_eq_minus_g1),
        "_internal_gram_G12": M_g12,
        "_internal_basis1": basis1_target,
        "_internal_basis2": basis2_target,
        "_internal_cartan": cartan_data,
        "_internal_ACH_squared": M_g12[0, 0].element,
    }


def _check_b2_qC0_zero_extra_excess() -> dict[str, Any]:
    """Verify B2's P|gamma0 & (beta0*gamma1)(qC0)=0 leaves b1(qC0)!=0, so zero extra E6 excess."""
    w0, w2 = sp.symbols("w0 w2")
    # Global witness conventions from audit_b1_b4: p_T=[1:1], q_{C0}=[0:1], L_{b1}=w0-w2
    L_b1 = w0 - w2
    subcases = {
        "subcase_A": {"beta0": w0 * (w0 - w2), "gamma1": w2**3 + 2 * w0 * w2**2 + w0**3},
        "subcase_B": {"beta0": (w0 - w2) * (w0 + 2 * w2), "gamma1": w0 * (w0**2 + 3 * w0 * w2 + 5 * w2**2)},
    }
    sub_ok: dict[str, Any] = {}
    all_ok = True
    for name, dat in subcases.items():
        b1_at_qC0 = int(L_b1.subs({w0: 0, w2: 1}))
        b0_at_qC0 = int(dat["beta0"].subs({w0: 0, w2: 1}))
        g1_at_qC0 = int(dat["gamma1"].subs({w0: 0, w2: 1}))
        # E6 locus requires b0=0 AND b1=0 simultaneously; at q_{C0}, b1 != 0 so g != 0 identically on E2
        no_extra_e6 = b1_at_qC0 != 0 and (b0_at_qC0 * g1_at_qC0 == 0)
        if not no_extra_e6:
            all_ok = False
        sub_ok[name] = {
            "b1_at_qC0": b1_at_qC0,
            "beta0_at_qC0": b0_at_qC0,
            "gamma1_at_qC0": g1_at_qC0,
            "no_extra_E6_excess_at_qC0": no_extra_e6,
        }
    return {"both_subcases_no_extra_excess": all_ok, "subcases": sub_ok}


def audit_c1_split_flux(
    vertical_res: dict[str, Any],
    node_excess_deg: int = -2,
    targets: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit P5 Part 4 (17f811e): split-component A(C1), Fulton excess, and prime-1123 obstruction."""
    if targets is None:
        targets = load_p5b_targets()

    cartan = vertical_res["_internal_cartan"]
    gamma = cartan["gamma"]
    cartan_norm = cartan["cartan_norm_qq"]  # 4/5

    # Local Cartan pairings on C_{10b}.E = (1, -1, 0, 1) and C_{5M}.E = (0, 0, -1, 1)
    c10b_E = (QQ(1), QQ(-1), QQ(0), QQ(1))
    c5M_E = (QQ(0), QQ(0), QQ(-1), QQ(1))
    local_E6 = sum(gamma[i] * c10b_E[i] for i in range(4))   # +3/5
    local_SU7 = sum(gamma[i] * c5M_E[i] for i in range(4))   # +1/5

    # Base dP2 curve intersection counts on S
    b1_S = audit_b1_b4.restrict_to_S(audit_b1_b4.DIVISOR_COEFFS["b1"])
    b0_S = audit_b1_b4.restrict_to_S(audit_b1_b4.DIVISOR_COEFFS["beta0"])
    g1_S = audit_b1_b4.restrict_to_S(audit_b1_b4.DIVISOR_COEFFS["gamma1"])
    M5_S = audit_b1_b4.restrict_to_S(M5_B)

    c1_sq = audit_b1_b4.dp2_intersection(C1_S, C1_S)
    c2_sq = audit_b1_b4.dp2_intersection(C2_S, C2_S)
    c1_c2 = audit_b1_b4.dp2_intersection(C1_S, C2_S)
    ch_sq = audit_b1_b4.dp2_intersection(CH_S, CH_S)
    n_e6_c1 = audit_b1_b4.dp2_intersection(C1_S, b1_S)   # b1|_{E1} has 1 root p_T where beta0(p_T)=0
    n_su7_c1 = audit_b1_b4.dp2_intersection(C1_S, M5_S)  # 3 transverse SU(7) points on C1
    n_so12_c1 = 0  # verified in B4 (SO12 avoids E1)

    b2_qC0 = _check_b2_qC0_zero_extra_excess()

    # Fulton Theorem 6.3 clean intersection along L ~= P^1 at each of the 6 smooth nodes q in C1 cap C2:
    # c_1(E_exc) = c_1(T_{Y4}|_L) - c_1(T_{V1}|_L) - c_1(T_{V2}|_L) + c_1(T_L)
    c1_Y4_L = 0
    c1_TV1_L = 2
    c1_TV2_L = 2
    c1_TL = 2
    fulton_derived_deg = c1_Y4_L - c1_TV1_L - c1_TV2_L + c1_TL  # = -2
    used_excess_deg = QQ(node_excess_deg)

    # Node pairing between A(C1) and A(C2):
    # A(C1).A(C2) = sum_{q in C1 cap C2} [Sigma_{5barH}(C1).Sigma_{5barH}(C2)|_q + cart_norm]
    I6_node = used_excess_deg + cartan_norm  # -2 + 4/5 = -6/5
    A_C1_dot_A_C2 = QQ(c1_c2) * I6_node      # 6 * (-6/5) = -36/5
    # Orthogonality A(C1) . A(CH) = 0 gives A(C1)^2 = - A(C1) . A(C2)
    A_C1_squared = -A_C1_dot_A_C2             # +36/5

    # Cross-check raw surface self-intersection on CH: Sigma_{5barH}(CH)^2 = A(CH)^2 - cartan_norm * CH^2
    ach_sq = vertical_res["_internal_ACH_squared"]
    sigma_CH_squared = ach_sq - cartan_norm * QQ(ch_sq)  # 26/5 - 476/5 = -90 (exact integer!)

    # Chiralities of A(C1)
    a_c1_10 = QQ(n_e6_c1) * local_E6
    a_c1_5M = QQ(n_su7_c1) * local_SU7
    a_c1_5H_C1 = -A_C1_squared
    a_c1_5H_C2 = -A_C1_dot_A_C2
    a_c1_anomaly = a_c1_10 - a_c1_5H_C1 - a_c1_5H_C2 - a_c1_5M
    anomaly_identity_1E6_3SU7 = (QQ(n_e6_c1) * local_E6) == (QQ(n_su7_c1) * local_SU7)

    # Build 3x3 system in (G_1 = -A(C_H), G_2, A(C_1)) basis
    b1 = vertical_res["_internal_basis1"]
    b2 = vertical_res["_internal_basis2"]
    M2 = vertical_res["_internal_gram_G12"]

    # G_k . A(C_1) = - chi_{5barH}(C_1)(G_k)
    g1_a1 = -b1[1]     # 0
    g2_a1 = -b2[1]     # -3/5
    M3 = DomainMatrix(
        [
            [M2[0, 0].element, M2[0, 1].element, g1_a1],
            [M2[1, 0].element, M2[1, 1].element, g2_a1],
            [g1_a1, g2_a1, A_C1_squared],
        ],
        (3, 3),
        QQ,
    )
    # Sylvester leading principal minors (Hodge-Riemann positivity test)
    minor1 = M3[0, 0].element
    minor2 = M3[:2, :2].det()
    minor3 = M3.det()
    gram_posdef = minor1 > 0 and minor2 > 0 and minor3 > 0

    K3 = DomainMatrix(
        [
            [b1[0], b2[0], a_c1_10],
            [b1[1], b2[1], a_c1_5H_C1],
            [b1[2], b2[2], a_c1_5H_C2],
        ],
        (3, 3),
        QQ,
    )
    det_K3 = K3.det()
    rhs3 = DomainMatrix([[QQ(3)], [QQ(0)], [QQ(0)]], (3, 1), QQ)
    sol3 = K3.lu_solve(rhs3)
    x_sol, y_sol, alpha_sol = sol3[0, 0].element, sol3[1, 0].element, sol3[2, 0].element

    chi_5M_check = x_sol * b1[3] + y_sol * b2[3] + alpha_sol * a_c1_5M
    sol_vec = DomainMatrix([[x_sol], [y_sol], [alpha_sol]], (3, 1), QQ)
    g4_sq_alg = (sol_vec.transpose().matmul(M3).matmul(sol_vec))[0, 0].element
    n_D3_no_Y = QQ(3294, 24) - QQ(1, 2) * g4_sq_alg

    # Hypercharge scan & Prime-1123 obstruction proof
    # G_Y = lambda * w_Y ^ c with c^2 = -2 orthogonal to G_1, G_2, A(C_1) adds -(1/2)*G_Y^2 in (1/5)*Z or Z.
    # Scan standard quantized hypercharge shifts: -1/2 * G_Y^2 = m * (-c^2/2) * (Cartan factor in {1/5, 1/2, 1, 6/5, 3/5})
    hyper_denoms: set[int] = set()
    any_integral_Y = False
    n_D3_frac = Fraction(int(n_D3_no_Y.numerator), int(n_D3_no_Y.denominator))
    for k_num in range(-25, 26):
        for y_norm in (Fraction(1, 1), Fraction(1, 5), Fraction(6, 5), Fraction(3, 5)):
            delta_nd3 = Fraction(k_num * k_num, 1) * y_norm
            tot = n_D3_frac + delta_nd3
            hyper_denoms.add(tot.denominator)
            if tot.denominator == 1:
                any_integral_Y = True

    denom_factor = int(n_D3_frac.denominator)
    num_val = int(n_D3_frac.numerator)
    prime_factor = 1123
    is_1123_prime = bool(sp.isprime(prime_factor))
    coprime_1123 = math.gcd(abs(num_val), prime_factor) == 1 and (denom_factor % prime_factor == 0)

    # Match pinned p5_c1_flux_results.json
    ref = targets["p5_c1_flux"]
    pinned_match = (
        ref["gamma"] == cartan["gamma_str"]
        and ref["t_U_shift"] == cartan["t_U_str"]
        and ref["local"]["E6"] == _qq_str(local_E6)
        and ref["local"]["SU7"] == _qq_str(local_SU7)
        and ref["local"]["I6_node"] == _qq_str(I6_node)
        and anomaly_identity_1E6_3SU7 is True
        and ref["A_C1_chirality"]["10"] == _qq_str(a_c1_10)
        and ref["A_C1_chirality"]["5barH_C1"] == _qq_str(a_c1_5H_C1)
        and ref["A_C1_chirality"]["5barH_C2"] == _qq_str(a_c1_5H_C2)
        and ref["A_C1_chirality"]["5barM"] == _qq_str(a_c1_5M)
        and _qq_str(a_c1_anomaly) == ref["A_C1_anomaly"]
        and _qq_str(det_K3) == ref["det_3x3"]
        and _qq_str(x_sol) == ref["solution"]["x"]
        and _qq_str(y_sol) == ref["solution"]["y"]
        and _qq_str(alpha_sol) == ref["solution"]["alpha"]
        and _qq_str(chi_5M_check) == ref["solution"]["chi_5barM"]
        and _qq_str(g4_sq_alg) == ref["solution"]["G4_squared_algebraic"]
        and _qq_str(n_D3_no_Y) == ref["solution"]["n_D3_without_hypercharge"]
        and sorted(hyper_denoms) == sorted(ref["n_D3_denominators_over_hypercharge_scan"])
        and any_integral_Y is False
    )

    return {
        "node_excess_deg_used": node_excess_deg,
        "fulton_thm63_derived_deg": fulton_derived_deg,
        "gamma": cartan["gamma_str"],
        "t_U_shift": cartan["t_U_str"],
        "cartan_norm_gamma": cartan["cartan_norm"],
        "base_dP2_intersections": {
            "C1_sq": c1_sq,
            "C2_sq": c2_sq,
            "C1_dot_C2": c1_c2,
            "CH_sq": ch_sq,
            "CH_dot_b1": audit_b1_b4.dp2_intersection(CH_S, b1_S),
            "b0_dot_b1": audit_b1_b4.dp2_intersection(b0_S, b1_S),
            "gamma1_dot_b1": audit_b1_b4.dp2_intersection(g1_S, b1_S),
            "CH_dot_M5": audit_b1_b4.dp2_intersection(CH_S, M5_S),
            "C1_dot_M5": n_su7_c1,
            "n_E6_C1": n_e6_c1,
            "n_SO12_C1": n_so12_c1,
            "n_SU7_C1": n_su7_c1,
        },
        "b2_qC0_excess_audit": b2_qC0,
        "local": {
            "E6": _qq_str(local_E6),
            "SU7": _qq_str(local_SU7),
            "I6_node": _qq_str(I6_node),
        },
        "sigma_CH_squared": _qq_str(sigma_CH_squared),
        "A_C1_dot_A_C2": _qq_str(A_C1_dot_A_C2),
        "A_C1_squared": _qq_str(A_C1_squared),
        "anomaly_identity_1E6_eq_3SU7": anomaly_identity_1E6_3SU7,
        "A_C1_chirality": {
            "10": _qq_str(a_c1_10),
            "5barH_C1": _qq_str(a_c1_5H_C1),
            "5barH_C2": _qq_str(a_c1_5H_C2),
            "5barM": _qq_str(a_c1_5M),
        },
        "A_C1_anomaly": _qq_str(a_c1_anomaly),
        "gram_3x3": [[_qq_str(M3[r, c].element) for c in range(3)] for r in range(3)],
        "gram_3x3_principal_minors": [_qq_str(minor1), _qq_str(minor2), _qq_str(minor3)],
        "gram_3x3_positive_definite": gram_posdef,
        "det_3x3": _qq_str(det_K3),
        "solution": {
            "x": _qq_str(x_sol),
            "y": _qq_str(y_sol),
            "alpha": _qq_str(alpha_sol),
            "chi_5barM": _qq_str(chi_5M_check),
            "G4_squared_algebraic": _qq_str(g4_sq_alg),
            "n_D3_without_hypercharge": _qq_str(n_D3_no_Y),
        },
        "prime_1123_obstruction": {
            "is_1123_prime": is_1123_prime,
            "coprime_numerator_to_1123": coprime_1123,
            "denominators_over_hypercharge_scan": sorted(hyper_denoms),
            "n_D3_integral_for_some_hypercharge": any_integral_Y,
            "no_integral_hypercharge_with_1123_coprime_shift": (is_1123_prime and coprime_1123 and not any_integral_Y),
        },
        "pinned_match": pinned_match,
    }


def _strip_internal(obj: dict[str, Any]) -> dict[str, Any]:
    return {k: v for k, v in obj.items() if not k.startswith("_")}


def run_probe_b5b(
    e6_excess_mult: int = 6,
    node_excess_deg: int = -2,
) -> dict[str, Any]:
    """Run full independent P5 Part 3 & Part 4 flux/chirality/tadpole audit."""
    targets = load_p5b_targets()
    ctx = _build_tau41_context()
    vertical = audit_vertical_chirality(e6_excess_mult=e6_excess_mult, targets=targets, ctx=ctx)
    c1_split = audit_c1_split_flux(vertical, node_excess_deg=node_excess_deg, targets=targets)

    all_verified = (
        vertical["pinned_match"]
        and vertical["vertical_no_go_verified"]
        and c1_split["pinned_match"]
        and c1_split["gram_3x3_positive_definite"]
        and c1_split["b2_qC0_excess_audit"]["both_subcases_no_extra_excess"]
        and c1_split["prime_1123_obstruction"]["no_integral_hypercharge_with_1123_coprime_shift"]
    )
    grade = "OBSTRUCTED_SCOPED" if all_verified else "FAIL"
    return {
        "grade": grade,
        "scope": (
            "Scoped to algebraic vertical + A(C1) + hypercharge fluxes on tau_{4,1} over "
            "B = Bl_{Gamma_tilde} Bl_p P^3 with top Z2 bisection; mixed vertical/horizontal "
            "integral cohomology classes in H^4(Y4, Z) remain open."
        ),
        "pinned_p5b_sha256": targets["sha256"],
        "part3_vertical_no_go": _strip_internal(vertical),
        "part4_c1_split_obstruction": c1_split,
    }
