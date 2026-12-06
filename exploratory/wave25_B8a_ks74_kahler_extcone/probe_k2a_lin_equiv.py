"""Probe K2a: Exact All-11/11 Case I Triangulation-Independent Linear-Equivalence Audit.

For every smooth CY3 hypersurface X in any MPCP FRST of a reflexive 4-polytope
Delta^circ (i.e. across ALL phases of the extended Kahler cone K_ext, invariant
under arbitrary 2-face and facet bistellar flops), toric linear equivalence gives:

    sum_{r in active} <m, v_r> tau_r(J) = 0   for every character m in M = Z^4,

where tau_r(J) = (1/2) int_{D_r cap X} J^2 >= 0 for every effective prime toric
divisor D_r (strictly positive on every uncontracted rigid divisor).

For every Case I mark in pinned B1b ``case1_p2_marks.json`` (11/11 marks across
6 polytopes: KS_74_4_04, KS_74_4_05, KS_74_4_28, KS_74_4_29, KS_75_3_08, KS_59_3_02):
  1. Computes the exact rational 4x4 forced companion volumes
     (tau_{star0}, tau_{star1}, tau_{star2}, tau_{K3}) under uniform KKLT alignment
     (tau_{SO8} = 6, tau_{E3} = 1, tau_S = 0) and under equal volumes (1, 1, 0).
  2. Solves the exact primal LP minimizing the bulk KKLT spread
     R* = max_{r in bulk} (tau_r / N_r) / min_{r in bulk} (tau_r / N_r)
     subject to sum_r v_r tau_r = 0, tau_r >= N_r (bulk), tau_comp >= 0, tau_S >= 0.
  3. Extracts and EXACTLY certifies over Q (Fraction, zero rounding error!) a
     primitive rational dual character m* in Z^4 proving the lower bound R >= R_cert*
     and matching the primal LP optimum R* to exact rational equality!
"""

from __future__ import annotations

import math
from fractions import Fraction
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import linprog

from pin_loader import LANE_DIR, strict_json_dumps, verify_and_load_pinned_inputs


def enumerate_active_rays_from_dual(
    dual_vertices_M: list[list[int]],
) -> tuple[list[tuple[int, int, int, int]], list[int]]:
    """Deterministically enumerate all lattice points in Delta^circ and its active rays.

    Uses the canonical B1b/B2/B7 ordering: origin (0,0,0,0) at index 0, followed
    by all nonzero lattice points in lexicographic order. Active rays are nonzero
    boundary points lying on >= 2 facets (not strictly interior to a 3-face).
    """
    dv = np.array(dual_vertices_M, dtype=int)
    bounds: list[tuple[int, int]] = []
    for k in range(4):
        c = np.zeros(4)
        c[k] = 1.0
        rmin = linprog(c, A_ub=-dv, b_ub=np.ones(len(dv)), bounds=(None, None), method="highs")
        rmax = linprog(-c, A_ub=-dv, b_ub=np.ones(len(dv)), bounds=(None, None), method="highs")
        if not (rmin.success and rmax.success):
            raise RuntimeError("Failed to bound primal polytope from dual vertices")
        bounds.append((int(math.ceil(rmin.fun - 1e-9)), int(math.floor(-rmax.fun + 1e-9))))

    pts_nz: list[tuple[int, int, int, int]] = []
    for x0 in range(bounds[0][0], bounds[0][1] + 1):
        for x1 in range(bounds[1][0], bounds[1][1] + 1):
            for x2 in range(bounds[2][0], bounds[2][1] + 1):
                for x3 in range(bounds[3][0], bounds[3][1] + 1):
                    if x0 == 0 and x1 == 0 and x2 == 0 and x3 == 0:
                        continue
                    ok = True
                    for i in range(len(dv)):
                        if dv[i, 0] * x0 + dv[i, 1] * x1 + dv[i, 2] * x2 + dv[i, 3] * x3 < -1:
                            ok = False
                            break
                    if ok:
                        pts_nz.append((x0, x1, x2, x3))
    pts_nz.sort()
    pts_all = [(0, 0, 0, 0)] + pts_nz

    active: list[int] = []
    for idx in range(1, len(pts_all)):
        p = pts_all[idx]
        on_facets = 0
        for i in range(len(dv)):
            if dv[i, 0] * p[0] + dv[i, 1] * p[1] + dv[i, 2] * p[2] + dv[i, 3] * p[3] == -1:
                on_facets += 1
        if on_facets >= 2:
            active.append(idx)
    return pts_all, active


def exact_solve_4x4(cols: list[tuple[int, int, int, int]], rhs: list[int]) -> tuple[int, list[Fraction]]:
    """Solve 4x4 integer linear system M x = rhs exactly over Q and return (det(M), x)."""
    A = [[Fraction(cols[c][r]) for c in range(4)] + [Fraction(rhs[r])] for r in range(4)]
    det = Fraction(1)
    for col in range(4):
        piv = next((r for r in range(col, 4) if A[r][col] != 0), None)
        if piv is None:
            return 0, []
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            det = -det
        pv = A[col][col]
        det *= pv
        A[col] = [x / pv for x in A[col]]
        for r in range(4):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                A[r] = [A[r][c] - f * A[col][c] for c in range(5)]
    if det.denominator != 1:
        raise RuntimeError(f"Non-integer determinant: {det}")
    return int(det), [A[r][4] for r in range(4)]


def _solve_rref_q(A: list[list[Fraction]], b: list[Fraction]) -> list[Fraction] | None:
    """Solve m x n exact rational linear system A x = b assuming full column rank (n <= m)."""
    if not A or not A[0]:
        return [] if all(v == 0 for v in b) else None
    m = len(A)
    n = len(A[0])
    M = [list(A[r]) + [b[r]] for r in range(m)]
    row = 0
    piv_cols: list[int] = []
    for col in range(n):
        piv = next((r for r in range(row, m) if M[r][col] != 0), None)
        if piv is None:
            continue
        M[row], M[piv] = M[piv], M[row]
        pv = M[row][col]
        M[row] = [x / pv for x in M[row]]
        for r in range(m):
            if r != row and M[r][col] != 0:
                f = M[r][col]
                M[r] = [M[r][c] - f * M[row][c] for c in range(n + 1)]
        piv_cols.append(col)
        row += 1
        if row == m:
            break
    if len(piv_cols) != n:
        return None
    for r in range(n, m):
        if M[r][n] != 0:
            return None
    return [M[i][n] for i in range(n)]


def certify_primal_witness(
    pts: list[tuple[int, int, int, int]],
    active: list[int],
    rS: int,
    so8: list[int],
    e3: list[int],
    comp: list[int],
    R_star: Fraction,
    tau: dict[int, Fraction],
    basic_rays: list[int],
) -> dict[str, Any]:
    """Independently certify an exact-Fraction primal witness tau attaining R <= R_star at tau_S = 0."""
    if set(tau.keys()) != set(active):
        raise RuntimeError("Primal witness ray set mismatch with active rays")
    if tau[rS] != 0:
        raise RuntimeError(f"Expected tau_S == 0 on primal witness, got {tau[rS]}")
    for r in comp:
        if tau[r] < 0:
            raise RuntimeError(f"Negative companion volume on ray {r}: {tau[r]}")
    for coord in range(4):
        bal = sum(Fraction(pts[r][coord]) * tau[r] for r in active)
        if bal != 0:
            raise RuntimeError(f"Primal witness linear-equivalence mismatch at coord {coord}: {bal}")
    ratios = [tau[r] / Fraction(6) for r in so8] + [tau[r] for r in e3]
    r_min = min(ratios)
    r_max = max(ratios)
    if r_min != Fraction(1) or r_max != R_star:
        raise RuntimeError(f"Primal witness spread mismatch: min={r_min}, max={r_max}, expected 1..{R_star}")
    return {
        "tau_S_exact": "0",
        "basic_rays": list(basic_rays),
        "primal_min_ratio_exact": str(r_min),
        "primal_max_ratio_exact": str(r_max),
        "linear_equivalence_residual_exact": ["0", "0", "0", "0"],
        "exact_strong_duality_certified": True,
        "tau_by_ray": {str(r): (str(int(tau[r])) if tau[r].denominator == 1 else str(tau[r])) for r in active},
    }


def _rationalize_dual_m(y: np.ndarray, max_den: int = 1000) -> list[int]:
    """Convert floating dual vector y in R^4 to a primitive integer character m in Z^4."""
    nz = [abs(float(v)) for v in y if abs(float(v)) > 1e-10]
    if not nz:
        return [0, 0, 0, 0]
    scale = min(nz)
    fracs = [Fraction(float(v) / scale).limit_denominator(max_den) for v in y]
    lcm_d = 1
    for f in fracs:
        lcm_d = math.lcm(lcm_d, f.denominator)
    ints = [int(f * lcm_d) for f in fracs]
    g = math.gcd(*[abs(x) for x in ints])
    if g > 1:
        ints = [x // g for x in ints]
    return ints


def certify_dual_character(
    pts: list[tuple[int, int, int, int]],
    m: list[int],
    so8: list[int],
    e3: list[int],
    non_bulk: list[int],
) -> dict[str, Any]:
    """Independently certify over exact Fraction the spread lower bound proved by character m in Z^4.

    Requires <m, v_r> <= 0 on all non-bulk rays (S, star0, star1, star2, K3) so that:
      sum_{r in bulk, w_r > 0} (w_r * N_r) * (tau_r / N_r)
        = sum_{r in bulk, w_r < 0} (|w_r| * N_r) * (tau_r / N_r)
          + sum_{r in non_bulk} (|w_r|) * tau_r
       >= (sum_{r in bulk, w_r < 0} |w_r| * N_r) * min_{b in bulk} (tau_b / N_b),

    yielding exact rational lower bound R >= neg_N / pos_N across ALL FRSTs in K_ext!
    """
    non_bulk_weights = {r: sum(m[k] * pts[r][k] for k in range(4)) for r in non_bulk}
    admissible = all(w <= 0 for w in non_bulk_weights.values())
    pos_N = 0
    neg_N = 0
    pos_rays: list[dict[str, Any]] = []
    neg_so8_count = 0
    neg_so8_wsum = 0
    neg_e3_count = 0
    neg_e3_wsum = 0
    pos_e3_only = True
    for r in so8:
        w = sum(m[k] * pts[r][k] for k in range(4))
        if w > 0:
            pos_N += 6 * w
            pos_e3_only = False
            pos_rays.append({"ray": r, "kind": "SO8", "N": 6, "weight": w})
        elif w < 0:
            neg_N += 6 * (-w)
            neg_so8_count += 1
            neg_so8_wsum += -w
    for r in e3:
        w = sum(m[k] * pts[r][k] for k in range(4))
        if w > 0:
            pos_N += w
            pos_rays.append({"ray": r, "kind": "E3", "N": 1, "weight": w})
        elif w < 0:
            neg_N += -w
            neg_e3_count += 1
            neg_e3_wsum += -w

    ratio_exact = Fraction(neg_N, pos_N) if (admissible and pos_N > 0) else Fraction(0)
    return {
        "m": list(m),
        "admissible_non_bulk_le_0": admissible,
        "non_bulk_weights": {str(k): v for k, v in non_bulk_weights.items()},
        "pos_bulk_N_weight_sum": pos_N,
        "neg_bulk_N_weight_sum": neg_N,
        "pos_rays_count": len(pos_rays),
        "pos_rays": pos_rays,
        "pos_e3_only": pos_e3_only,
        "neg_so8_count": neg_so8_count,
        "neg_so8_weight_sum": neg_so8_wsum,
        "neg_e3_count": neg_e3_count,
        "neg_e3_weight_sum": neg_e3_wsum,
        "certified_ratio_exact": str(ratio_exact),
        "certified_ratio_float": float(ratio_exact),
    }


def analyze_case1_mark(mark: dict[str, Any]) -> dict[str, Any]:
    """Run exact 4x4 forced-companion + primal-dual LP linear-equivalence audit on one Case I mark."""
    pts, active = enumerate_active_rays_from_dual(mark["dual_vertices_M"])
    rS = int(mark["target_ray"])
    star = [int(x) for x in mark["star_verts"]]
    pt = [int(x) for x in mark["parity_t"]]

    k3_cands = [r for r in active if pts[r][0] > 0]
    if len(k3_cands) != 1:
        raise RuntimeError(f"Expected unique K3 apex ray with x0>0, got {k3_cands}")
    k3 = k3_cands[0]

    o7_all = [r for r in active if all((pts[r][k] - pt[k]) % 2 == 0 for k in range(4))]
    so8 = [r for r in o7_all if r != rS and r != k3]
    e3 = [r for r in active if r not in o7_all and r not in star and r != k3]
    comp = list(star) + [k3]
    bulk = so8 + e3
    Ns = [6] * len(so8) + [1] * len(e3)

    if len(bulk) + 1 + len(comp) != len(active):
        raise RuntimeError(f"Active ray partition mismatch on {mark['id']}")
    if len(so8) != int(mark["so8_condenser_count"]) or len(e3) != int(mark["e3_condenser_count"]):
        raise RuntimeError(
            f"Condenser count mismatch on {mark['id']}: "
            f"got ({len(so8)}, {len(e3)}) vs pinned ({mark['so8_condenser_count']}, {mark['e3_condenser_count']})"
        )

    # 1. Exact 4x4 forced companion volumes under (6,1) and (1,1) at tau_S = 0
    rhs_61 = [-(6 * sum(pts[r][k] for r in so8) + sum(pts[r][k] for r in e3)) for k in range(4)]
    rhs_11 = [-(sum(pts[r][k] for r in so8) + sum(pts[r][k] for r in e3)) for k in range(4)]
    det_comp, comp_61 = exact_solve_4x4([pts[r] for r in comp], rhs_61)
    _, comp_11 = exact_solve_4x4([pts[r] for r in comp], rhs_11)
    all_comp_61_nonneg = all(x >= 0 for x in comp_61)
    all_comp_61_pos = all(x > 0 for x in comp_61)

    # 2. Primal LP minimizing R = max(tau_a/N_a) / min(tau_b/N_b) over ALL tau_bulk >= N_b, tau_nonbulk >= 0
    n_b = len(bulk)
    non_bulk = [rS] + comp
    n_vars = n_b + len(non_bulk) + 1
    c_obj = np.zeros(n_vars)
    c_obj[-1] = 1.0
    A_eq = np.zeros((4, n_vars))
    for i, r in enumerate(bulk):
        A_eq[:, i] = pts[r]
    for j, r in enumerate(non_bulk):
        A_eq[:, n_b + j] = pts[r]
    b_eq = np.zeros(4)
    A_ub = np.zeros((n_b, n_vars))
    b_ub = np.zeros(n_b)
    for i in range(n_b):
        A_ub[i, i] = 1.0
        A_ub[i, -1] = -float(Ns[i])

    bounds_free_S = [(float(Ns[i]), None) for i in range(n_b)] + [(0.0, None)] * len(non_bulk) + [(1.0, None)]
    res_free = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds_free_S, method="highs")
    if not res_free.success:
        raise RuntimeError(f"Primal LP failed on {mark['id']}: {res_free.message}")

    bounds_tauS0 = (
        [(float(Ns[i]), None) for i in range(n_b)]
        + [(0.0, 0.0)]
        + [(0.0, None)] * len(comp)
        + [(1.0, None)]
    )
    res_S0 = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds_tauS0, method="highs")
    if not res_S0.success:
        raise RuntimeError(f"Contracted tau_S=0 LP failed on {mark['id']}: {res_S0.message}")

    # 3. Extract and exact-Fraction-certify BOTH the dual character m* (R >= R*)
    #    AND an exact-Fraction primal witness tau (R <= R* at tau_S = 0), certifying
    #    strong LP duality R_primal == R_dual == R* over Q with zero float reliance!
    dual_y = np.array(res_free.eqlin.marginals, dtype=float)
    dual_cert: dict[str, Any] | None = None
    if res_free.fun > 1.0 + 1e-9:
        for sign in (1.0, -1.0):
            cand_m = _rationalize_dual_m(sign * dual_y)
            cert = certify_dual_character(pts, cand_m, so8, e3, non_bulk)
            if cert["admissible_non_bulk_le_0"] and abs(cert["certified_ratio_float"] - float(res_free.fun)) < 1e-9:
                dual_cert = cert
                break
        if dual_cert is None:
            raise RuntimeError(f"Could not rationalize exact dual m* for {mark['id']} (R*={res_free.fun})")
        R_star_q = Fraction(dual_cert["certified_ratio_exact"])
        exact_R_star = str(R_star_q)

        # Build exact-Fraction primal witness on hyperplane <m*, v_r> = 0 from tau_S=0 basic support
        m_star = dual_cert["m"]
        x_s0 = res_S0.x
        tau_q: dict[int, Fraction] = {rS: Fraction(0)}
        basic_spec: list[tuple[int, Fraction, Fraction | None]] = []
        for i, r in enumerate(bulk):
            w = sum(m_star[k] * pts[r][k] for k in range(4))
            lb = Fraction(Ns[i])
            ub = Fraction(Ns[i]) * R_star_q
            if w > 0:
                tau_q[r] = ub
            elif w < 0:
                tau_q[r] = lb
            else:
                if abs(float(x_s0[i]) - float(lb)) < 1e-6:
                    tau_q[r] = lb
                elif abs(float(x_s0[i]) - float(ub)) < 1e-6:
                    tau_q[r] = ub
                else:
                    basic_spec.append((r, lb, ub))
        for j, r in enumerate(comp):
            w = sum(m_star[k] * pts[r][k] for k in range(4))
            val_x = float(x_s0[n_b + 1 + j])
            if w < 0 or val_x < 1e-6:
                tau_q[r] = Fraction(0)
            else:
                basic_spec.append((r, Fraction(0), None))
        rhs_b = [-sum(Fraction(pts[r][k]) * tau_q[r] for r in tau_q) for k in range(4)]
        A_b = [[Fraction(pts[b[0]][k]) for b in basic_spec] for k in range(4)]
        sol_b = _solve_rref_q(A_b, rhs_b)
        if sol_b is None:
            raise RuntimeError(f"Exact primal witness linear solve failed on {mark['id']}")
        for (r, lb, ub), val in zip(basic_spec, sol_b):
            if val < lb or (ub is not None and val > ub):
                raise RuntimeError(f"Exact primal witness out of bounds on {mark['id']} ray {r}: {val}")
            tau_q[r] = val
        primal_cert = certify_primal_witness(
            pts, active, rS, so8, e3, comp, R_star_q, tau_q, [b[0] for b in basic_spec]
        )
    else:
        R_star_q = Fraction(1)
        exact_R_star = "1"
        tau_q = {rS: Fraction(0)}
        for r in so8:
            tau_q[r] = Fraction(6)
        for r in e3:
            tau_q[r] = Fraction(1)
        for j, r in enumerate(comp):
            tau_q[r] = comp_61[j]
        primal_cert = certify_primal_witness(pts, active, rS, so8, e3, comp, R_star_q, tau_q, [])

    return {
        "mark_id": mark["id"],
        "parent_polytope_id": mark["parent_polytope_id"],
        "h11": int(mark["h11"]),
        "h21": int(mark["h21"]),
        "chi": 2 * (int(mark["h11"]) - int(mark["h21"])),
        "target_ray": rS,
        "star_verts": star,
        "k3_ray": k3,
        "k3_coord": list(pts[k3]),
        "primal_fan_sha256": mark["primal_fan_sha256"],
        "parity_t": pt,
        "active_count": len(active),
        "so8_count": len(so8),
        "e3_count": len(e3),
        "bulk_count": len(bulk),
        "complementary_4x4_det": det_comp,
        "forced_comp_volumes_uniform_6_1_tauS0": [str(x) for x in comp_61],
        "forced_comp_volumes_equal_1_1_tauS0": [str(x) for x in comp_11],
        "uniform_6_1_feasible_in_linear_equiv": bool(all_comp_61_nonneg),
        "uniform_6_1_all_comp_strictly_positive": bool(all_comp_61_pos),
        "lp_min_kklt_spread_tauS_ge_0": float(res_free.fun),
        "lp_min_kklt_spread_tauS_eq_0": float(res_S0.fun),
        "exact_min_kklt_spread": exact_R_star,
        "triangulation_independent_obstructed": bool(R_star_q > Fraction(1)),
        "exact_dual_certificate": dual_cert,
        "exact_primal_witness": primal_cert,
    }


def run_probe_k2a(lane_dir: Path = LANE_DIR, write_output: bool = True) -> dict[str, Any]:
    """Run Probe K2a across all 11/11 pinned B1b Case I marks and verify invariants."""
    _, blobs, pin_audit = verify_and_load_pinned_inputs(lane_dir)
    marks = blobs["B1b_case1_marks"]["case1_marks"]
    if len(marks) != 11:
        raise ValueError(f"Expected 11 Case I marks, got {len(marks)}")

    records = [analyze_case1_mark(m) for m in marks]

    obstructed_h11_ge_74 = [r for r in records if r["h11"] >= 74 and r["triangulation_independent_obstructed"]]
    total_h11_ge_74 = [r for r in records if r["h11"] >= 74]
    feasible_controls = [r for r in records if not r["triangulation_independent_obstructed"]]

    # Cross-check headline sharp numbers
    by_id = {r["mark_id"]: r for r in records}
    r11 = by_id["KS_74_4_04_CASE1_R11_782c8242"]
    r13 = by_id["KS_74_4_04_CASE1_R13_7fc44ead"]
    r69 = by_id["KS_74_4_28_CASE1_R69_53b6e8b0"]
    r59_7 = by_id["KS_59_3_02_CASE1_R7_c6d57df3"]
    r59_27 = by_id["KS_59_3_02_CASE1_R27_71d95d44"]

    assert r11["exact_min_kklt_spread"] == "101/3"
    assert r13["exact_min_kklt_spread"] == "101/3"
    assert r11["exact_dual_certificate"]["m"] == [1, 1, 0, 0]
    assert r69["exact_min_kklt_spread"] == "107/39"
    assert r59_7["exact_min_kklt_spread"] == "1"
    assert r59_27["exact_min_kklt_spread"] == "1"
    assert len(obstructed_h11_ge_74) == 9 and len(total_h11_ge_74) == 9
    assert len(feasible_controls) == 2

    out = {
        "schema_version": "wave25-B8a-probe-k2a-lin-equiv-v1",
        "probe": "K2a",
        "pin_audit": pin_audit,
        "total_case1_marks_audited": len(records),
        "h11_ge_74_marks_total": len(total_h11_ge_74),
        "h11_ge_74_marks_triangulation_independently_obstructed": len(obstructed_h11_ge_74),
        "uniform_6_1_feasible_controls_count": len(feasible_controls),
        "uniform_6_1_feasible_control_ids": [r["mark_id"] for r in feasible_controls],
        "headline_summary": {
            "KS_74_4_04_R11_exact_spread": r11["exact_min_kklt_spread"],
            "KS_74_4_04_R11_dual_m": r11["exact_dual_certificate"]["m"],
            "KS_74_4_04_R13_exact_spread": r13["exact_min_kklt_spread"],
            "KS_74_4_28_R69_exact_spread": r69["exact_min_kklt_spread"],
            "KS_74_4_28_R69_dual_m": r69["exact_dual_certificate"]["m"],
            "KS_59_3_02_R7_exact_spread": r59_7["exact_min_kklt_spread"],
            "KS_59_3_02_R7_forced_comp": r59_7["forced_comp_volumes_uniform_6_1_tauS0"],
        },
        "scope_note": (
            "Certifies exact triangulation-independent and flop-independent toric linear-equivalence "
            "obstructions across all smooth MPCP FRSTs in K_ext under equal-action KKLT targets "
            "tau_r/N_r = const (N_SO8=6, N_E3=1). Non-uniform Pfaffian hierarchies (A_a != A_b) "
            "and alternate high-L polytopes outside the 11 B1b Case I marks remain outside this "
            "linear-equivalence obstruction alone."
        ),
        "records": records,
    }
    if write_output:
        res_dir = lane_dir / "results"
        res_dir.mkdir(parents=True, exist_ok=True)
        (res_dir / "k2a_lin_equiv_all11.json").write_text(
            strict_json_dumps(out), encoding="utf-8"
        )
    return out


if __name__ == "__main__":
    summary = run_probe_k2a()
    print(
        f"K2a OK: {summary['total_case1_marks_audited']} marks | "
        f"h11>=74 obstructed: {summary['h11_ge_74_marks_triangulation_independently_obstructed']}/"
        f"{summary['h11_ge_74_marks_total']} | "
        f"R*=1 controls: {summary['uniform_6_1_feasible_control_ids']}"
    )
