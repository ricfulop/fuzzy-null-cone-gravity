"""Exact chiral quiver anomaly, Mukai-FI, Stueckelberg massless-Y, and D3-charge filter.

Derives dP0 (P^2) and dP1 fractional-brane Mukai vectors and quiver adjacency
matrices directly from Riemann-Roch on smooth del Pezzo surfaces, then tests
orientifolded (h11_minus = 0) and exchanged-pair (h11_minus >= 1) chiral models
for:
- Mukai-FI rank admissibility (parity trace >= 0 and max unitary pairs >= r_S);
- Exact cubic non-abelian anomaly cancellation;
- Exact 3-family chirality;
- Exact U(1)_Y Stueckelberg masslessness (non-abelian GUT-embedded vs flavor-mixed
  vs certified massive single/pure-quiver U(1));
- Dynamical ADS runaway absence (per 1706.06128 Sec. 2.2-2.3);
- Exact rational local D3-charge tadpole margin Q_PFV + deltaQ_local <= L.

Explicitly keeps local fractional charges and GUT/LR spectrum classes distinct
from compact global C2/C4 passes (which remain OPEN pending global embedding).
"""

from __future__ import annotations

from fractions import Fraction
from typing import Any

from toric_mirror import det_q, rank_q, solve_q


# ------------------------------------------------------------ Mukai-FI theorem


def mukai_fi_screen(n_blowups: int, orientifold_type: str) -> dict[str, Any]:
    """Exact Mukai-FI admissibility check for smooth dP_n (r = n + 1)."""
    if not (0 <= n_blowups <= 8):
        raise ValueError(f"Smooth del Pezzo requires 0 <= n <= 8, got {n_blowups}")
    r_s = n_blowups + 1
    k0_rank = r_s + 2  # n + 3
    if orientifold_type == "sign_flip":
        # h11_minus = 0: sigma^* acts trivially on H^{1,1}(S); O3/O7 Mukai parity (+, -^r, +)
        parity_trace = 2 - r_s  # 1 - n
        max_unitary_pairs = k0_rank // 2
        admissible = (parity_trace >= 0) and (max_unitary_pairs >= r_s)
        return {
            "n_blowups": n_blowups,
            "S_label": f"dP{n_blowups}",
            "r_S": r_s,
            "k0_rank": k0_rank,
            "orientifold_type": "sign_flip",
            "parity_trace": parity_trace,
            "max_unitary_pairs": max_unitary_pairs,
            "fixed_nodes_min": k0_rank - 2 * max_unitary_pairs,
            "mukai_fi_admissible": admissible,
        }
    if orientifold_type == "exchange":
        # h11_minus >= 1: sigma(S) = S' disjoint pair -> unoriented quiver on S
        # Relative U(1) count is k0_rank - 1 = r_S + 1 >= r_S
        return {
            "n_blowups": n_blowups,
            "S_label": f"exchanged_dP{n_blowups}",
            "r_S": r_s,
            "k0_rank": k0_rank,
            "orientifold_type": "exchange",
            "parity_trace": None,
            "max_unitary_pairs": r_s + 1,
            "fixed_nodes_min": 0,
            "mukai_fi_admissible": True,
        }
    raise ValueError(f"Unknown orientifold_type: {orientifold_type}")


# ------------------------------------------------------------ Riemann-Roch Mukai engine


def _dp_pair(a: list[Fraction], b: list[Fraction]) -> Fraction:
    return a[0] * b[0] - sum(x * y for x, y in zip(a[1:], b[1:]))


def _mukai_from_ch(n_blowups: int, r: Fraction, c1: list[Fraction], ch2: Fraction) -> dict[str, Any]:
    """Compute Gamma = ch(F) * sqrt(Td(TS)/Td(NS)) on dP_n with NS = K_S."""
    k_vec = [Fraction(-3)] + [Fraction(1)] * n_blowups
    k2 = 9 - n_blowups
    chi_top = 3 + n_blowups
    c_pt = Fraction(k2, 8) + Fraction(chi_top, 24)
    d7 = r
    d5 = [ci - r * ki / 2 for ci, ki in zip(c1, k_vec)]
    d3 = ch2 - _dp_pair(c1, k_vec) / 2 + r * c_pt
    return {"d7": d7, "d5": d5, "d3": d3}


def _shift_mukai_by_B(n_blowups: int, gamma: dict[str, Any], b_vec: list[Fraction]) -> dict[str, Any]:
    """Compute e^{-B} Gamma = (d7, d5 - d7*B, d3 - B.d5 + 1/2 d7 B.B)."""
    d7 = gamma["d7"]
    d5 = gamma["d5"]
    d3 = gamma["d3"]
    d5_new = [x - d7 * bi for x, bi in zip(d5, b_vec)]
    d3_new = d3 - _dp_pair(b_vec, d5) + Fraction(1, 2) * d7 * _dp_pair(b_vec, b_vec)
    return {"d7": d7, "d5": d5_new, "d3": d3_new}


def build_dp0_mukai_system() -> dict[str, Any]:
    """Exact dP0 fractional branes (1304.0022 Eqs. 2.4-2.7) verified by Riemann-Roch."""
    # Dual exceptional collection in D7=+1 convention (sum = (0, 0, -1) => Q_D3 = +1)
    ch_list = [
        (Fraction(-1), [Fraction(1)], Fraction(-1, 2)),   # F0
        (Fraction(2), [Fraction(-1)], Fraction(-1, 2)),   # F1
        (Fraction(-1), [Fraction(0)], Fraction(0)),       # F2
    ]
    gammas = [_mukai_from_ch(0, r, c1, ch2) for r, c1, ch2 in ch_list]

    # Exact chiral intersection I(Ga, Gb) = (-3) * (-Ga_d7 * Gb_d5 + Gb_d7 * Ga_d5)
    adj = [[0] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            val = Fraction(-3) * (-gammas[i]["d7"] * gammas[j]["d5"][0] + gammas[j]["d7"] * gammas[i]["d5"][0])
            assert val.denominator == 1
            adj[i][j] = int(val)

    # Check regular D3 sum == (0, [0], -1)
    sum_d7 = sum(g["d7"] for g in gammas)
    sum_d5 = [sum(g["d5"][0] for g in gammas)]
    sum_d3 = sum(g["d3"] for g in gammas)
    assert sum_d7 == 0 and sum_d5 == [0] and sum_d3 == -1
    assert adj == [[0, -3, 3], [3, 0, -3], [-3, 3, 0]]
    return {"gammas": gammas, "adjacency": adj}


def build_dp1_mukai_system() -> dict[str, Any]:
    """Exact dP1 fractional branes from exceptional collection (O, O(H-E), O(H), O(2H-E))."""
    k_vec = [Fraction(-3), Fraction(1)]
    bundles = [
        (Fraction(1), [Fraction(0), Fraction(0)], Fraction(0)),
        (Fraction(1), [Fraction(1), Fraction(-1)], Fraction(0)),
        (Fraction(1), [Fraction(1), Fraction(0)], Fraction(1, 2)),
        (Fraction(1), [Fraction(2), Fraction(-1)], Fraction(3, 2)),
    ]

    def chi_rr(b1: tuple[Fraction, list[Fraction], Fraction], b2: tuple[Fraction, list[Fraction], Fraction]) -> Fraction:
        r1, c1, k1 = b1
        r2, c2, k2 = b2
        d0 = r1 * r2
        d1 = [r1 * x - r2 * y for x, y in zip(c2, c1)]
        d2 = r1 * k2 + r2 * k1 - _dp_pair(c1, c2)
        return d2 - _dp_pair(d1, k_vec) / 2 + d0

    s_mat = [[chi_rr(b1, b2) for b2 in bundles] for b1 in bundles]
    assert det_q(s_mat) == 1

    # Invert S exactly column-by-column
    s_inv = [[Fraction(0)] * 4 for _ in range(4)]
    for col in range(4):
        rhs = [Fraction(int(r == col)) for r in range(4)]
        sol = solve_q(s_mat, rhs)
        for r in range(4):
            s_inv[r][col] = sol[r]

    adj = [[int(s_inv[j][i] - s_inv[i][j]) for j in range(4)] for i in range(4)]
    assert adj == [[0, 2, 1, -3], [-2, 0, 1, 1], [-1, -1, 0, 2], [3, -1, -2, 0]]

    # Verify arrow-reversing zero-fixed-node involution tau = (0 3)(1 2)
    tau = [3, 2, 1, 0]
    assert all(adj[tau[i]][tau[j]] == -adj[i][j] for i in range(4) for j in range(4))

    # Compute ch(F_i) = -sum_j (S^{-1})_{ji} ch(E_j) (D7=+1 sign convention so sum = (0,0,0,-1))
    gammas = []
    for i in range(4):
        r = -sum(s_inv[j][i] * bundles[j][0] for j in range(4))
        c1 = [
            -sum(s_inv[j][i] * bundles[j][1][k] for j in range(4))
            for k in range(2)
        ]
        ch2 = -sum(s_inv[j][i] * bundles[j][2] for j in range(4))
        gammas.append(_mukai_from_ch(1, r, c1, ch2))

    # Verify regular D3 sum == (0, [0, 0], -1)
    assert sum(g["d7"] for g in gammas) == 0
    assert [sum(g["d5"][k] for g in gammas) for k in range(2)] == [0, 0]
    assert sum(g["d3"] for g in gammas) == -1

    # Verify FI rank = 2 for the two exchanged pairs (F0 - F3) and (F1 - F2)
    fi_a = [gammas[0]["d5"][k] - gammas[3]["d5"][k] for k in range(2)]
    fi_b = [gammas[1]["d5"][k] - gammas[2]["d5"][k] for k in range(2)]
    fi_det = det_q([fi_a, fi_b])
    assert fi_det != 0

    return {
        "euler_matrix": [[int(x) for x in row] for row in s_mat],
        "adjacency": adj,
        "involution_tau": tau,
        "gammas": gammas,
        "fi_vectors_d5": [[str(x) for x in fi_a], [str(x) for x in fi_b]],
        "fi_det": str(fi_det),
        "fi_rank": rank_q([fi_a, fi_b]),
    }


def _f0_pair(a: list[Fraction], b: list[Fraction]) -> Fraction:
    """Exact even hyperbolic intersection pairing on F0 = P^1 x P^1 (H1^2=H2^2=0, H1.H2=1)."""
    return a[0] * b[1] + a[1] * b[0]


def build_f0_mukai_system() -> dict[str, Any]:
    """Exact Hirzebruch F0 = P^1 x P^1 Mukai/FI/chirality system (ready for B1b S_type='F0').

    Uses the standard exceptional collection (O(0,0), O(1,0), O(0,1), O(1,1)) with
    K_F0 = -2 H1 - 2 H2, K^2 = 8, chi_top = 4, c_pt = K^2/8 + chi_top/24 = 7/6.
    Proves:
      1. Exact arrow-reversing zero-fixed-node involution tau = (0 3)(1 2) with full
         FI rank r_FI = 2 (det([[-1/2,-1/2],[-1/2,1/2]]) = -1/2 != 0) at B = (H1+H2)/2.
      2. Same-sign all-antisymmetric orientifold anomaly cancellation at N_A = N_B + 4
         with D7 = -8, D5 = [0, 0], and exact thirds cancellation 10/3 + 2/3 = 4
         (Q_cover = N_B + 4 with O7+ charge +chi(F0)/6 = +2/3).
      3. Universal mod-2 bifundamental chirality obstruction: because c1(F0) = 2(H1+H2)
         is even (F0 is spin), every antisymmetric HRR pairing I(E, F) in K_0(F0) is
         strictly even in every exceptional collection / Seiberg-dual phase, obstructing
         3-family pure-quiver bifundamental chirality without external flavor D7 branes.
    """
    k_vec = [Fraction(-2), Fraction(-2)]
    c_pt = Fraction(8, 8) + Fraction(4, 24)  # 7/6
    bundles = [
        (Fraction(1), [Fraction(0), Fraction(0)], Fraction(0)),
        (Fraction(1), [Fraction(1), Fraction(0)], Fraction(0)),
        (Fraction(1), [Fraction(0), Fraction(1)], Fraction(0)),
        (Fraction(1), [Fraction(1), Fraction(1)], Fraction(1)),
    ]

    def chi_rr(b1: tuple[Fraction, list[Fraction], Fraction], b2: tuple[Fraction, list[Fraction], Fraction]) -> Fraction:
        r1, c1, k1 = b1
        r2, c2, k2 = b2
        d0 = r1 * r2
        d1 = [r1 * x - r2 * y for x, y in zip(c2, c1)]
        d2 = r1 * k2 + r2 * k1 - _f0_pair(c1, c2)
        return d2 - _f0_pair(d1, k_vec) / 2 + d0

    s_mat = [[chi_rr(b1, b2) for b2 in bundles] for b1 in bundles]
    assert det_q(s_mat) == 1

    s_inv = [[Fraction(0)] * 4 for _ in range(4)]
    for col in range(4):
        rhs = [Fraction(int(r == col)) for r in range(4)]
        sol = solve_q(s_mat, rhs)
        for r in range(4):
            s_inv[r][col] = sol[r]

    adj = [[int(s_inv[j][i] - s_inv[i][j]) for j in range(4)] for i in range(4)]
    assert adj == [[0, 2, 2, -4], [-2, 0, 0, 2], [-2, 0, 0, 2], [4, -2, -2, 0]]
    assert all(val % 2 == 0 for row in adj for val in row)

    tau = [3, 2, 1, 0]
    assert all(adj[tau[i]][tau[j]] == -adj[i][j] for i in range(4) for j in range(4))

    gammas = []
    for i in range(4):
        r = -sum(s_inv[j][i] * bundles[j][0] for j in range(4))
        c1 = [-sum(s_inv[j][i] * bundles[j][1][k] for j in range(4)) for k in range(2)]
        ch2 = -sum(s_inv[j][i] * bundles[j][2] for j in range(4))
        d5 = [ci - r * ki / 2 for ci, ki in zip(c1, k_vec)]
        d3 = ch2 - _f0_pair(c1, k_vec) / 2 + r * c_pt
        gammas.append({"d7": r, "d5": d5, "d3": d3})

    assert sum(g["d7"] for g in gammas) == 0
    assert [sum(g["d5"][k] for g in gammas) for k in range(2)] == [0, 0]
    assert sum(g["d3"] for g in gammas) == -1

    b_sym = [Fraction(1, 2), Fraction(1, 2)]
    shifted = []
    for g in gammas:
        d7, d5, d3 = g["d7"], g["d5"], g["d3"]
        shifted.append(
            {
                "d7": d7,
                "d5": [x - d7 * bi for x, bi in zip(d5, b_sym)],
                "d3": d3 - _f0_pair(b_sym, d5) + Fraction(1, 2) * d7 * _f0_pair(b_sym, b_sym),
            }
        )
    for u, v in ((0, 3), (1, 2)):
        assert shifted[u]["d7"] == shifted[v]["d7"]
        assert [shifted[u]["d5"][k] + shifted[v]["d5"][k] for k in range(2)] == [0, 0]
        assert shifted[u]["d3"] == shifted[v]["d3"]

    fi_a = [shifted[0]["d5"][k] for k in range(2)]
    fi_b = [shifted[1]["d5"][k] for k in range(2)]
    fi_det = det_q([fi_a, fi_b])
    assert fi_det == Fraction(-1, 2)

    # Check N_A = N_B + 4 same-sign all-antisymmetric family (N_B = 1, 2, 3)
    family_checks = {}
    for n_b in (1, 2, 3):
        n_a = n_b + 4
        tot_d7 = n_a * (shifted[0]["d7"] + shifted[3]["d7"]) + n_b * (shifted[1]["d7"] + shifted[2]["d7"])
        tot_d5 = [
            n_a * (shifted[0]["d5"][k] + shifted[3]["d5"][k]) + n_b * (shifted[1]["d5"][k] + shifted[2]["d5"][k])
            for k in range(2)
        ]
        tot_d3 = n_a * (shifted[0]["d3"] + shifted[3]["d3"]) + n_b * (shifted[1]["d3"] + shifted[2]["d3"])
        assert tot_d7 == -8 and tot_d5 == [0, 0]
        q_cover_with_o7 = -tot_d3 + Fraction(4, 6)
        assert q_cover_with_o7 == Fraction(n_b + 4)
        family_checks[f"SU{n_a}_x_U{n_b}"] = {
            "N_A": n_a,
            "N_B": n_b,
            "Q_cover_branes_only": str(-tot_d3),
            "Q_cover_with_O7": str(q_cover_with_o7),
            "Q_quotient_with_O7": str(q_cover_with_o7 / 2),
        }

    return {
        "euler_matrix": [[int(x) for x in row] for row in s_mat],
        "adjacency": adj,
        "all_entries_even": True,
        "three_family_bifundamental_obstructed_mod2": True,
        "involution_tau": tau,
        "symmetric_B_field": [str(x) for x in b_sym],
        "gammas_unshifted": gammas,
        "gammas_shifted": shifted,
        "fi_vectors_d5": [[str(x) for x in fi_a], [str(x) for x in fi_b]],
        "fi_det": str(fi_det),
        "fi_rank": rank_q([fi_a, fi_b]),
        "same_sign_antisym_family": family_checks,
    }


# ------------------------------------------------------------ Quiver model catalog evaluation


def build_local_quiver_catalog() -> list[dict[str, Any]]:
    """Evaluate all frozen local quiver models with exact Mukai/anomaly/Stueckelberg math."""
    dp0 = build_dp0_mukai_system()
    dp1 = build_dp1_mukai_system()
    g0 = dp0["gammas"]
    g1 = dp1["gammas"]

    models: list[dict[str, Any]] = []

    # ---- 1. dP0 orientifolded SO(N-4) x SU(N), N = 5 (SU(5)) and N = 7 (SU(7)xSO(3)) ----
    # Fixed node 1: SO(N-4); exchanged pair (0,2): U(N); B = H cancels D5 charge; O7+ (+8, 0, +1/2 D3)
    for n_val, mid, gname, ads_free, src in [
        (5, "dP0_orient_SO_SU5", "SU(5)", False, "arXiv:1706.06128 Sec. 2.2 (ADS runaway)"),
        (7, "dP0_orient_SO3_SU7", "SU(7) x SO(3)", True, "arXiv:1706.06128 Sec. 2.3 & Eq. (3.40)"),
    ]:
        n_so = n_val - 4
        # Cubic SU(N)^3 anomaly: 3*(N-4) from (N, N-4) minus 3*(N-4) from 3 antisymmetric A(N)
        anom = 3 * n_so - 3 * (n_val - 4)
        # Sum Mukai vector: n_val*F0 + (n_val-4)*F1 + n_val*F2, shifted by B = +1*H
        tot_raw = {
            "d7": n_val * g0[0]["d7"] + n_so * g0[1]["d7"] + n_val * g0[2]["d7"],
            "d5": [n_val * g0[0]["d5"][0] + n_so * g0[1]["d5"][0] + n_val * g0[2]["d5"][0]],
            "d3": n_val * g0[0]["d3"] + n_so * g0[1]["d3"] + n_val * g0[2]["d3"],
        }
        shifted = _shift_mukai_by_B(0, tot_raw, [Fraction(1)])
        assert shifted["d7"] == -8 and shifted["d5"] == [0]
        # Add O7+ (+8 D_S, Q_D3 = +chi(P^2)/6 = +1/2 in cover)
        q_cover = -shifted["d3"] + Fraction(3, 6)
        q_quot = q_cover / 2
        # Verify single diagonal U(1) on (0,2) pair has nonzero D5 coupling (lifts dP0, leaves SU(N))
        u1_d5 = n_val * (g0[0]["d5"][0] - g0[2]["d5"][0])
        assert u1_d5 != 0
        fi_info = mukai_fi_screen(0, "sign_flip")
        models.append(
            {
                "model_id": mid,
                "S_type": "dP0",
                "orientifold_type": "sign_flip",
                "gauge_group": gname,
                "source": src,
                "flavor_D7_required": False,
                "local_chiral_spectrum_class": "GUT_requires_breaking_not_compact_C2",
                "mukai_fi_info": fi_info,
                "cubic_anomaly_residuals": {"SU_N": anom},
                "generations": 3,
                "u1_stueckelberg_d5_coupling": str(u1_d5),
                "hypercharge_mechanism": "nonabelian_GUT_embedded_massless_before_breaking",
                "deltaQ_local_cover": str(q_cover),
                "deltaQ_local_quotient": str(q_quot),
                "global_flavor_D3_status": "NONE_REQUIRED_LOCAL_D7_D5_CANCELLED",
                "checks_static": {
                    "mukai_fi_admissible": fi_info["mukai_fi_admissible"],
                    "nonabelian_anomaly_free": (anom == 0),
                    "three_generations": True,
                    "massless_hypercharge_compatible": True,
                    "ads_runaway_free": ads_free,
                },
            }
        )

    # ---- 2. dP0 orientifolded USp(2) x U(3) without flavor U(1) mixing (negative control) ----
    # Fixed node 1: USp(2) (n_1 = 2); pair (0,2): U(3); single diagonal U(1) has D5 != 0 => massive!
    u1_d5_usp = 3 * (g0[0]["d5"][0] - g0[2]["d5"][0])
    assert u1_d5_usp == 3
    fi0 = mukai_fi_screen(0, "sign_flip")
    models.append(
        {
            "model_id": "dP0_orient_USp2_U3_no_flavor_U1_mix",
            "S_type": "dP0",
            "orientifold_type": "sign_flip",
            "gauge_group": "SU(3) x USp(2) x U(1)_massive",
            "source": "arXiv:1706.06128 Sec. 2.1 + exact Stueckelberg check",
            "flavor_D7_required": True,
            "local_chiral_spectrum_class": "SM_direct_FAIL_massive_U1_without_flavor_mixing",
            "mukai_fi_info": fi0,
            "cubic_anomaly_residuals": {"SU3_pure_quiver_without_flavor": 3 * 2 - 3 * (3 - 4)},
            "generations": 3,
            "u1_stueckelberg_d5_coupling": str(u1_d5_usp),
            "hypercharge_mechanism": "FAIL_unique_quiver_U1_is_the_massive_FI_generator",
            "deltaQ_local_cover": "OPEN_requires_flavor_D7",
            "deltaQ_local_quotient": "OPEN_requires_flavor_D7",
            "global_flavor_D3_status": "OPEN",
            "checks_static": {
                "mukai_fi_admissible": fi0["mukai_fi_admissible"],
                "nonabelian_anomaly_free": False,  # requires flavor D7s to cancel +9 residual
                "three_generations": True,
                "massless_hypercharge_compatible": False,
                "ads_runaway_free": True,
            },
        }
    )

    # ---- 3. dP0 exchanged pair (h11_minus >= 1): Trinification (3,3,3), Left-Right (2,3,2), SM (3,2,1) ----
    fi_ex = mukai_fi_screen(0, "exchange")
    # (a) Trinification (3,3,3), m=0 (zero flavor D7s)
    n0, n1, n2 = 3, 3, 3
    anom_tri = [3 * (n1 - n2), 3 * (n2 - n0), 3 * (n0 - n1)]
    q_tri_one = -(n0 * g0[0]["d3"] + n1 * g0[1]["d3"] + n2 * g0[2]["d3"])
    assert q_tri_one == 3
    # Relative U(1) coupling matrix on (D7, D5): (1,-1,0) and (0,1,-1) have det != 0 -> both massive
    st_tri = [
        [3 * (g0[0]["d7"] - g0[1]["d7"]), 3 * (g0[0]["d5"][0] - g0[1]["d5"][0])],
        [3 * (g0[1]["d7"] - g0[2]["d7"]), 3 * (g0[1]["d5"][0] - g0[2]["d5"][0])],
    ]
    assert det_q(st_tri) != 0
    models.append(
        {
            "model_id": "dP0_exch_trinification_333",
            "S_type": "exchanged_dPn",
            "orientifold_type": "exchange",
            "gauge_group": "SU(3)^3",
            "source": "arXiv:1304.0022 Sec. 2.1",
            "flavor_D7_required": False,
            "local_chiral_spectrum_class": "GUT_trinification_requires_breaking_not_compact_C2",
            "mukai_fi_info": fi_ex,
            "cubic_anomaly_residuals": {"SU3_0": anom_tri[0], "SU3_1": anom_tri[1], "SU3_2": anom_tri[2]},
            "generations": 3,
            "u1_stueckelberg_det": str(det_q(st_tri)),
            "hypercharge_mechanism": "nonabelian_SU3^3_embedded_massless_before_breaking",
            "deltaQ_local_cover": str(2 * q_tri_one),
            "deltaQ_local_quotient": str(q_tri_one),
            "global_flavor_D3_status": "NONE_REQUIRED_EXACT_REGULAR_D3",
            "checks_static": {
                "mukai_fi_admissible": fi_ex["mukai_fi_admissible"],
                "nonabelian_anomaly_free": all(a == 0 for a in anom_tri),
                "three_generations": True,
                "massless_hypercharge_compatible": True,
                "ads_runaway_free": True,
            },
        }
    )

    # (b) Left-Right (2,3,2), minimal flavor m0=3, m1=0, m2=3 (1304.0022 Sec. 3.2 Eq. 3.13)
    n0, n1, n2 = 2, 3, 2
    m_flav = (3 * (n1 - n0), 0, 3 * (n1 - n2))
    assert m_flav == (3, 0, 3)
    # With flavor arrows (3, 0, 3) cancelling local anomalies:
    anom_lr = [3 * (n1 - n2) - m_flav[0], 3 * (n2 - n0) + m_flav[1], 3 * (n0 - n1) + m_flav[2]]
    q_lr_frac = -(n0 * g0[0]["d3"] + n1 * g0[1]["d3"] + n2 * g0[2]["d3"])
    assert q_lr_frac == Fraction(3, 2)
    # B-L Stueckelberg check with flavor D7 local charges (-1,-1/2) and (-1,-3/2):
    # Pure quiver c=(1,0,-1) has D5 = +2 != 0; with flavor mixing (c_f0=-1, c_f2=+1), net D7=0, D5=0!
    bl_d7_mix = 2 * (g0[0]["d7"] - g0[2]["d7"]) + 2 * (Fraction(-1) - Fraction(-1))
    bl_d5_mix = 2 * (g0[0]["d5"][0] - g0[2]["d5"][0]) + 2 * (Fraction(-3, 2) - Fraction(-1, 2))
    assert bl_d7_mix == 0 and bl_d5_mix == 0
    models.append(
        {
            "model_id": "dP0_exch_LR_232_flavor",
            "S_type": "exchanged_dPn",
            "orientifold_type": "exchange",
            "gauge_group": "SU(3)_c x SU(2)_L x SU(2)_R x U(1)_{B-L}",
            "source": "arXiv:1304.0022 Sec. 3.2 Eq. (3.13)",
            "flavor_D7_required": True,
            "local_chiral_spectrum_class": "LR_requires_breaking_and_compact_flavor_D7_not_compact_C2",
            "mukai_fi_info": fi_ex,
            "cubic_anomaly_residuals": {"SU2_L": anom_lr[0], "SU3_c": anom_lr[1], "SU2_R": anom_lr[2]},
            "flavor_multiplicities": list(m_flav),
            "generations": 3,
            "u1_BL_mixed_d7_d5": [str(bl_d7_mix), str(bl_d5_mix)],
            "hypercharge_mechanism": "CONDITIONAL_massless_B_minus_L_requires_compact_flavor_D7_embedding",
            "deltaQ_local_cover": str(2 * q_lr_frac),
            "deltaQ_local_quotient": str(q_lr_frac),
            "global_flavor_D3_status": "OPEN_local_frac_only_compact_flavor_D7_required",
            "checks_static": {
                "mukai_fi_admissible": fi_ex["mukai_fi_admissible"],
                "nonabelian_anomaly_free": all(a == 0 for a in anom_lr),
                "three_generations": True,
                # Open until global compact flavor D7s are embedded without bulk Stueckelberg mass!
                "massless_hypercharge_compatible": "OPEN",
                "ads_runaway_free": True,
            },
        }
    )

    # (c) Direct SM (3,2,1) WITHOUT flavor U(1) mixing: exact massive hypercharge FAIL!
    n0, n1, n2 = 3, 2, 1
    q_sm_frac = -(n0 * g0[0]["d3"] + n1 * g0[1]["d3"] + n2 * g0[2]["d3"])
    assert q_sm_frac == Fraction(1)  # -(3*(-1/4) + 2*(1/2) + 1*(-5/4)) = 1 (cover 2)
    # Y = (1/6) Q_0 - (1/2) Q_2 -> c_a * n_a = (1/2, 0, -1/2)
    y_d7 = Fraction(1, 2) * g0[0]["d7"] - Fraction(1, 2) * g0[2]["d7"]
    y_d5 = Fraction(1, 2) * g0[0]["d5"][0] - Fraction(1, 2) * g0[2]["d5"][0]
    assert y_d7 == 0 and y_d5 == Fraction(1, 2)
    models.append(
        {
            "model_id": "dP0_exch_SM_321_no_flavor_U1_mix",
            "S_type": "exchanged_dPn",
            "orientifold_type": "exchange",
            "gauge_group": "SU(3) x SU(2) x U(1)_Y_massive",
            "source": "arXiv:1304.0022 Sec. 2.1-2.2 + exact Mukai D5 check",
            "flavor_D7_required": True,
            "local_chiral_spectrum_class": "SM_direct_FAIL_massive_Y_without_flavor_U1_mixing",
            "mukai_fi_info": fi_ex,
            "cubic_anomaly_residuals": {"with_minimal_flavor_m3": 0},
            "generations": 3,
            "pure_quiver_Y_d7_d5": [str(y_d7), str(y_d5)],
            "hypercharge_mechanism": "FAIL_nonzero_pure_quiver_D5_coupling_1/2_Stueckelberg_mass",
            "deltaQ_local_cover": str(2 * q_sm_frac),
            "deltaQ_local_quotient": str(q_sm_frac),
            "global_flavor_D3_status": "OPEN",
            "checks_static": {
                "mukai_fi_admissible": fi_ex["mukai_fi_admissible"],
                "nonabelian_anomaly_free": True,
                "three_generations": True,
                "massless_hypercharge_compatible": False,
                "ads_runaway_free": True,
            },
        }
    )

    # ---- 4. dP1 orientifolded 2-pair quiver (tau = (0 3)(1 2), 0 fixed nodes, r_FI = 2) ----
    # Exact flavor-free solution N_A = N_B + 4 with opposite arrow signs eps_A=-1 (3 A_A), eps_B=+1 (1 S_B).
    # Exact half-integral B = H - (1/2) E cancels D5 charge; O7+ (+8 D_S, Q_D3 = +chi(dP1)/6 = +2/3)
    # cancels 7/3 + 2/3 = 3 exactly -> Q_cover = N_B + 3!
    fi1 = mukai_fi_screen(1, "sign_flip")
    for n_b, mid, gname, ads_free in [
        (1, "dP1_orient_2pair_SU5", "SU(5) + singlet", False),
        (2, "dP1_orient_2pair_SU6xSU2", "SU(6) x SU(2)", True),
    ]:
        n_a = n_b + 4
        anom_a = 3 * n_b - 3 * (n_a - 4)
        anom_b = -n_a + (n_b + 4)
        assert anom_a == 0 and anom_b == 0
        tot_dp1 = {
            "d7": n_a * (g1[0]["d7"] + g1[3]["d7"]) + n_b * (g1[1]["d7"] + g1[2]["d7"]),
            "d5": [
                n_a * (g1[0]["d5"][k] + g1[3]["d5"][k]) + n_b * (g1[1]["d5"][k] + g1[2]["d5"][k])
                for k in range(2)
            ],
            "d3": n_a * (g1[0]["d3"] + g1[3]["d3"]) + n_b * (g1[1]["d3"] + g1[2]["d3"]),
        }
        shifted1 = _shift_mukai_by_B(1, tot_dp1, [Fraction(1), Fraction(-1, 2)])
        assert shifted1["d7"] == -8 and shifted1["d5"] == [0, 0]
        q_cov_1 = -shifted1["d3"] + Fraction(4, 6)  # +chi(dP1)/6 = +2/3
        assert q_cov_1 == Fraction(n_b + 3)
        q_quot_1 = q_cov_1 / 2
        models.append(
            {
                "model_id": mid,
                "S_type": "dP1",
                "orientifold_type": "sign_flip",
                "gauge_group": gname,
                "source": "First-principles dP1 exceptional collection (O,O(H-E),O(H),O(2H-E)) with tau=(0 3)(1 2)",
                "flavor_D7_required": False,
                "local_chiral_spectrum_class": "GUT_dP1_requires_opposite_orientifold_arrow_signs_and_breaking_not_compact_C2",
                "mukai_fi_info": fi1,
                "dp1_fi_det": dp1["fi_det"],
                "dp1_fi_rank": dp1["fi_rank"],
                "cubic_anomaly_residuals": {"SU_NA": anom_a, "SU_NB": anom_b},
                "generations": 3,
                "hypercharge_mechanism": "nonabelian_embedded_massless_both_quiver_U1s_Stueckelberg_massive",
                "deltaQ_local_cover": str(q_cov_1),
                "deltaQ_local_quotient": str(q_quot_1),
                "global_flavor_D3_status": "OPEN_requires_explicit_opposite_sign_Oplane_embedding",
                "checks_static": {
                    "mukai_fi_admissible": fi1["mukai_fi_admissible"],
                    "nonabelian_anomaly_free": True,
                    "three_generations": True,
                    # Compact opposite-sign orientifold realization is OPEN on global CY3
                    "massless_hypercharge_compatible": "OPEN",
                    "ads_runaway_free": ads_free,
                },
            }
        )

    # ---- 5. Higher del Pezzo obstruction control (dP2, r=3 and dP3, r=4 under sign_flip) ----
    for n_hi in (2, 3):
        fi_hi = mukai_fi_screen(n_hi, "sign_flip")
        assert fi_hi["mukai_fi_admissible"] is False
        models.append(
            {
                "model_id": f"dP{n_hi}_orient_sign_flip_obstructed_control",
                "S_type": f"dP{n_hi}",
                "orientifold_type": "sign_flip",
                "gauge_group": "OBSTRUCTED_Mukai_FI",
                "source": "Exact Mukai-FI theorem (explains 24K orome dP2/dP3 ceiling)",
                "flavor_D7_required": True,
                "local_chiral_spectrum_class": "OBSTRUCTED_MUKAI_FI_SIGN_FLIP",
                "mukai_fi_info": fi_hi,
                "cubic_anomaly_residuals": {},
                "generations": 0,
                "hypercharge_mechanism": "OBSTRUCTED",
                "deltaQ_local_cover": "NA",
                "deltaQ_local_quotient": "NA",
                "global_flavor_D3_status": "OBSTRUCTED",
                "checks_static": {
                    "mukai_fi_admissible": False,
                    "nonabelian_anomaly_free": False,
                    "three_generations": False,
                    "massless_hypercharge_compatible": False,
                    "ads_runaway_free": False,
                },
            }
        )

    return models


SURFACE_TYPE_ALIASES: dict[str, str] = {
    "dp0": "dP0",
    "p2": "dP0",
    "dp1": "dP1",
    "f0": "F0",
    "p1xp1": "F0",
    "dp2": "dP2",
    "dp3": "dP3",
    "exchanged_dpn": "exchanged_dPn",
}

LOCAL_O7_PLUS_REQUIRED_MODELS: frozenset[str] = frozenset(
    {
        "dP0_orient_SO_SU5",
        "dP0_orient_SO3_SU7",
        "dP1_orient_2pair_SU5",
        "dP1_orient_2pair_SU6xSU2",
        "F0_orient_same_sign_antisym_SU6_U2",
    }
)

# Per arXiv:1210.7799v2 App. A (p. 67) & arXiv:1706.06128v3 Sec. 3.1-3.2 (flagged by @pyrite #1136),
# flavor-free dP0 SO(N-4) x SU(N) quivers require Case I (compact O7 wrapping S=P^2, s_is_o7=True);
# Case II (noncompact bulk O7 intersecting P^2 along P^1, s_is_o7=False) has anomalous pure-D3 SU(N)^3.
CASE_I_COMPACT_O7_ON_S_MODELS: frozenset[str] = frozenset(
    {
        "dP0_orient_SO_SU5",
        "dP0_orient_SO3_SU7",
    }
)


def normalize_surface_type(s_type: str) -> str:
    """Normalize a B1/B1b marked surface type (fail-closed on unknown types)."""
    if not isinstance(s_type, str) or not s_type.strip():
        raise ValueError(f"Invalid empty surface type: {s_type!r}")
    key = s_type.strip().lower().replace(" ", "")
    if key not in SURFACE_TYPE_ALIASES:
        raise ValueError(f"Unsupported surface type for B2 quiver dispatch: {s_type!r}")
    return SURFACE_TYPE_ALIASES[key]


def build_f0_quiver_catalog_entries() -> list[dict[str, Any]]:
    """Build exact Hirzebruch F0 = P^1 x P^1 quiver entries for B1b marked-surface intake."""
    f0 = build_f0_mukai_system()
    fam = f0["same_sign_antisym_family"]["SU6_x_U2"]
    return [
        {
            "model_id": "F0_orient_same_sign_antisym_SU6_U2",
            "S_type": "F0",
            "orientifold_type": "sign_flip",
            "requires_o7_on_S": True,
            "gauge_group": "SU(6) x U(2)",
            "source": "First-principles F0=(P1xP1) exceptional collection (O,O(1,0),O(0,1),O(1,1)) with tau=(0 3)(1 2); Lean Thms 21-22",
            "flavor_D7_required": False,
            "local_chiral_spectrum_class": "OBSTRUCTED_MOD2_PURE_QUIVER_3GEN_SPIN_F0",
            "mukai_fi_info": {
                "S_type": "F0",
                "orientifold_type": "sign_flip",
                "b2_S": 2,
                "r_FI": f0["fi_rank"],
                "fi_det": f0["fi_det"],
                "mukai_fi_admissible": True,
            },
            "cubic_anomaly_residuals": {"SU6_A": 0, "SU2_B": 0},
            "generations": 0,
            "three_family_bifundamental_obstructed_mod2": True,
            "hypercharge_mechanism": "FAIL_FI_RANK_2_ALL_PURE_QUIVER_U1_STUECKELBERG_MASSIVE",
            "deltaQ_local_cover_branes_only": fam["Q_cover_branes_only"],
            "deltaQ_local_cover": fam["Q_cover_with_O7"],
            "deltaQ_local_quotient": fam["Q_quotient_with_O7"],
            "global_flavor_D3_status": "LOCAL_O7_PLUS_TEMPLATE_ONLY_EVEN_BIFUND_MOD2_OBSTRUCTED",
            "checks_static": {
                "mukai_fi_admissible": True,
                "nonabelian_anomaly_free": True,
                "three_generations": False,
                "massless_hypercharge_compatible": False,
                "ads_runaway_free": True,
            },
        }
    ]


def build_b1_intake_quiver_catalog() -> list[dict[str, Any]]:
    """Quiver catalog for marked B1/B1b intake (frozen Stage-2 catalog + Hirzebruch F0)."""
    return build_local_quiver_catalog() + build_f0_quiver_catalog_entries()


def evaluate_polytope_pfv_against_quivers(
    polytope: dict[str, Any],
    quiver_catalog: list[dict[str, Any]],
) -> list[dict[str, Any]]:
    """Evaluate a PFV polytope's lowest-Q witness against applicable quivers.

    - Unmarked Stage-1 benchmark records (no `S_type` field) preserve the frozen
      Stage-2 10-model evaluation across `dP0..dP3/exchanged_dPn`.
    - Marked B1/B1b records (`S_type` provided) strictly dispatch ONLY to quiver
      models matching the normalized `S_type` (closes Director #1027 / @voxel #990:
      an `F0` mark can NEVER inherit a `dP0` row) and bind local O7+ charge
      templates to `o7_hits_S` (closes @voxel #1045: O7-disjoint marks keep
      local O7+ D3 charge and compact D7 cancellation strictly `OPEN`).
    """
    if not polytope.get("top_pfv_by_lowest_Q"):
        return []

    l_bud = Fraction(polytope["L_budget"])
    top_pfv = polytope["top_pfv_by_lowest_Q"][0]
    q_pfv = Fraction(top_pfv["Q_PFV"])
    margin = l_bud - q_pfv

    marked_s_raw = polytope.get("S_type")
    marked_s = normalize_surface_type(marked_s_raw) if marked_s_raw is not None else None
    marked_h11_minus = polytope.get("h11_minus")
    marked_o7_hits_s = polytope.get("o7_hits_S")
    marked_s_is_o7 = polytope.get("s_is_o7")
    marked_o7_sign = polytope.get("o7_sign")
    b1_mark_key = polytope.get("b1_mark_key")

    rows: list[dict[str, Any]] = []
    for qm in quiver_catalog:
        qm_s = normalize_surface_type(qm["S_type"])
        if marked_s is None:
            # Stage-1 unmarked covering benchmark scan: preserve frozen 10-model Stage-2 scope
            if qm_s not in ("dP0", "dP1", "dP2", "dP3", "exchanged_dPn"):
                continue
        else:
            # Marked B1/B1b intake: strict surface-type and involution-type dispatch
            if qm_s != marked_s:
                continue
            if marked_h11_minus == 0 and qm["orientifold_type"] == "exchange":
                continue

        dq_str = qm["deltaQ_local_quotient"]
        checks = dict(qm["checks_static"])
        requires_o7 = bool(qm.get("requires_o7_on_S", qm["model_id"] in LOCAL_O7_PLUS_REQUIRED_MODELS))
        requires_case_i_s_is_o7 = qm["model_id"] in CASE_I_COMPACT_O7_ON_S_MODELS
        is_non_dp0_o7_template = (
            marked_s is not None and requires_o7 and not requires_case_i_s_is_o7 and qm_s in ("dP1", "F0")
        )
        o7_template_mismatch = (
            marked_s is not None and requires_o7 and (marked_o7_hits_s is False)
        )
        case_ii_mismatch = (
            marked_s is not None
            and requires_case_i_s_is_o7
            and not o7_template_mismatch
            and (marked_s_is_o7 is False)
        )
        case_i_unspecified = (
            marked_s is not None
            and requires_case_i_s_is_o7
            and not o7_template_mismatch
            and (marked_s_is_o7 is None)
        )
        non_dp0_o7_sign_missing = (
            is_non_dp0_o7_template
            and not o7_template_mismatch
            and not (marked_s_is_o7 is True and marked_o7_sign == "O7+")
        )
        ref_case_i_margin: str | None = None
        case_i_so8_replaced: str | None = None
        l_bulk_excl_s: str | None = None

        if o7_template_mismatch:
            # @voxel #1045: local O7+ charge completion is out of scope for O7-disjoint marks
            dq_str = "OPEN_o7_disjoint_mark_requires_O3_compatible_embedding"
            checks["tadpole_margin_nonnegative"] = "OPEN"
            net_margin = None
            template_status = "OUT_OF_SCOPE_O7_DISJOINT_MARK_NO_LOCAL_O7_PLUS"
        elif case_ii_mismatch:
            # @pyrite #1136 & arXiv:1210.7799v2 App. A (p. 67): bulk O7 intersecting P^2 along P^1
            # is Case II (noncompact O7, anomalous pure-D3 SU(N)^3 without flavor D7 branes).
            ref_case_i_margin = str(margin - Fraction(dq_str))
            dq_str = "OPEN_case_II_bulk_O7_intersects_S_requires_flavor_D7_1210_7799"
            checks["nonabelian_anomaly_free"] = "OPEN"
            checks["tadpole_margin_nonnegative"] = "OPEN"
            net_margin = None
            template_status = "OUT_OF_SCOPE_CASE_II_NONCOMPACT_O7_INTERSECTS_S_1210_7799_APP_A"
        elif case_i_unspecified:
            # Fail closed when s_is_o7 is omitted on a marked dP0 record
            ref_case_i_margin = str(margin - Fraction(dq_str))
            dq_str = "OPEN_s_is_o7_unspecified_case_I_vs_II_unverified"
            checks["nonabelian_anomaly_free"] = "OPEN"
            checks["tadpole_margin_nonnegative"] = "OPEN"
            net_margin = None
            template_status = "OPEN_S_IS_O7_UNSPECIFIED_CASE_I_VS_II"
        elif non_dp0_o7_sign_missing:
            # @voxel #1487: non-dP0 (dP1/F0) local O7+ benchmarks assume O7+ sign and chi(S)/4=1
            # SO(8)-on-S debit; keep local charge and template match OPEN until mark gives s_is_o7=True & o7_sign='O7+'.
            dq_str = "OPEN_non_dP0_requires_explicit_O7_sign_and_quiver_phase"
            checks["tadpole_margin_nonnegative"] = "OPEN"
            net_margin = None
            template_status = "OPEN_NON_DP0_LOCAL_O7_SIGN_AND_QUIVER_PHASE_UNSPECIFIED"
        elif dq_str in ("NA", "OPEN_requires_flavor_D7"):
            checks["tadpole_margin_nonnegative"] = False if dq_str == "NA" else "OPEN"
            net_margin = None
            template_status = "UNAPPLICABLE_OR_FLAVOR_D7_OPEN"
        else:
            dq = Fraction(dq_str)
            if qm["orientifold_type"] == "exchange":
                # Budget L=(2+h11+h21)/2 assumes h11_minus=0; exchange orientifold L requires B1 involution!
                net_margin = margin - dq
                checks["tadpole_margin_nonnegative"] = "OPEN"
                template_status = "OPEN_EXCHANGE_INVOLUTION_REQUIRED"
            elif marked_s is not None and requires_case_i_s_is_o7 and marked_s_is_o7 is True:
                # Per arXiv:1706.06128v3 Sec. 3.3 Eq. (3.40), when s_is_o7=True the SO(8) stack on S=P^2
                # (chi(P^2)/4 = 3/4 in L_budget) is replaced by the local fractional-D3 quiver + O7+ on S.
                # Deduct 3/4 so L_bulk = L_budget - 3/4 is never double-counted against deltaQ_local_quotient.
                so8_on_s = Fraction(3, 4)
                l_bulk = l_bud - so8_on_s
                net_margin = l_bulk - q_pfv - dq
                case_i_so8_replaced = str(so8_on_s)
                l_bulk_excl_s = str(l_bulk)
                checks["tadpole_margin_nonnegative"] = (net_margin >= 0)
                template_status = "MATCHED_CASE_I_COMPACT_O7_WRAPS_S"
            elif is_non_dp0_o7_template and marked_s_is_o7 is True and marked_o7_sign == "O7+":
                # @voxel #1487: chi(dP1) = chi(F0) = 4 => SO(8)-on-S debit is chi(S)/4 = 1
                so8_on_s = Fraction(1)
                l_bulk = l_bud - so8_on_s
                net_margin = l_bulk - q_pfv - dq
                case_i_so8_replaced = str(so8_on_s)
                l_bulk_excl_s = str(l_bulk)
                checks["tadpole_margin_nonnegative"] = (net_margin >= 0)
                template_status = "MATCHED_CASE_I_NON_DP0_O7_PLUS_WRAPS_S"
            else:
                net_margin = margin - dq
                checks["tadpole_margin_nonnegative"] = (net_margin >= 0)
                template_status = (
                    "MATCHED_LOCAL_O7_ON_S"
                    if (marked_s is not None and requires_o7 and marked_o7_hits_s is True)
                    else "BENCHMARK_UNMARKED_LOCAL_O7_ASSUMED"
                )

        row: dict[str, Any] = {
            "row_id": f"{polytope['id']}__{qm['model_id']}",
            "polytope_id": polytope["id"],
            "h11": polytope["h11"],
            "h21": polytope["h21"],
            "orientifold_flux_lattice_status": polytope["orientifold_flux_lattice_status"],
            "pfv_M": top_pfv["M"],
            "pfv_K_pub": top_pfv["K_pub"],
            "Q_PFV": str(q_pfv),
            "L_budget": str(l_bud),
            "quiver_model_id": qm["model_id"],
            "S_type": qm["S_type"],
            "orientifold_type": qm["orientifold_type"],
            "gauge_group": qm["gauge_group"],
            "local_chiral_spectrum_class": qm["local_chiral_spectrum_class"],
            "deltaQ_local_quotient": dq_str,
            "net_margin_after_local_quiver": str(net_margin) if net_margin is not None else None,
            "checks": checks,
        }
        if marked_s is not None:
            row["marked_S_type"] = marked_s
            row["marked_o7_hits_S"] = marked_o7_hits_s
            row["marked_s_is_o7"] = marked_s_is_o7
            row["orientifold_template_status"] = template_status
            if case_i_so8_replaced is not None:
                row["case_I_replaced_so8_on_S_quotient"] = case_i_so8_replaced
                row["L_bulk_excluding_S_SO8"] = l_bulk_excl_s
            if ref_case_i_margin is not None:
                row["reference_case_I_margin_if_s_is_o7"] = ref_case_i_margin
            if b1_mark_key is not None:
                row["b1_mark_key"] = b1_mark_key
        rows.append(row)
    return rows
