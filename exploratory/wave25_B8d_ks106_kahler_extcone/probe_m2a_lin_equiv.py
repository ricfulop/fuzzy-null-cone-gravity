"""Probe M2a: Exact All-10/10 High-L Case I Strong Primal-Dual Linear-Equivalence Audit.

For every smooth CY3 hypersurface X in any MPCP FRST of a reflexive 4-polytope
Delta^circ (invariant across ALL phases of the extended Kahler cone K_ext under
arbitrary 2-face and facet bistellar flops), toric linear equivalence gives:

    sum_{r in active} <m, v_r> tau_r(J) = 0   for every character m in M = Z^4,

where tau_r(J) = (1/2) int_{D_r cap X} J^2 >= 0 for every effective prime toric
divisor D_r.

Across ALL 10/10 certified high-L Case I marks in pinned B1c ``b1c_results.json``
(6 marks on KS_106_4_17: dP0/dP1/F0 at R19 & R30; plus 4 dP0 marks on KS_114_4_05,
KS_114_4_03, KS_110_4_03, KS_86_4_01 reconstructed directly from pinned
``champion_polytopes.json``):
  1. Verifies exact active ray partition (S, star_verts, unique K3 apex ray,
     rigid SO(8) condensers, rigid E3 condensers) against B1c pins.
  2. For all 6/6 dP0 marks, computes the exact rational 4x4 forced companion
     volumes under uniform (6,1) and equal (1,1) bulk targets at tau_S = 0.
  3. Solves the exact primal LP minimizing the bulk KKLT spread
     R* = max_{r in bulk}(tau_r/N_r) / min_{r in bulk}(tau_r/N_r)
     for BOTH universal tau_S >= 0 and contracted tau_S = 0.
  4. Certifies over exact Python Fraction (zero float reliance!) BOTH:
       - a primitive integer dual character m* in Z^4 proving R >= R_dual*
         across ALL triangulations in K_ext; AND
       - an exact rational primal witness tau in Q_{>=0}^{|A|} at tau_S = 0
         attaining R_primal == R_dual == R* with exact [0,0,0,0] linear-equivalence
         residual (strong LP duality over Q).
  5. Additionally reports the K3-disjoint 86-condenser (23 SO(8) + 63 K3-disjoint E3)
     sensitivity audit on KS_106_4_17 R19 & R30 per @voxel #9068.
"""

from __future__ import annotations

import itertools
import math
from fractions import Fraction
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import linprog

from pin_loader import LANE_DIR, strict_json_dumps, verify_and_load_all_pins


def enumerate_active_rays_from_dual(
    dual_vertices_M: list[list[int]],
) -> tuple[list[tuple[int, int, int, int]], list[int]]:
    """Deterministically enumerate all lattice points in Delta^circ and its active rays.

    Canonical ordering: origin (0,0,0,0) at index 0, followed by all nonzero
    lattice points in lexicographic order. Active rays lie on >= 2 facets of
    Delta^circ (i.e. not strictly interior to any 3-dimensional facet).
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

    # Vectorized slice enumeration over (x0, x1) for fast exact enumeration on h11<=114
    x2_arr = np.arange(bounds[2][0], bounds[2][1] + 1, dtype=np.int64)
    x3_arr = np.arange(bounds[3][0], bounds[3][1] + 1, dtype=np.int64)
    g2, g3 = np.meshgrid(x2_arr, x3_arr, indexing="ij")
    g2f = g2.ravel()
    g3f = g3.ravel()
    c23 = g2f[:, None] * dv[:, 2][None, :] + g3f[:, None] * dv[:, 3][None, :]

    pts_nz: list[tuple[int, int, int, int]] = []
    for x0 in range(bounds[0][0], bounds[0][1] + 1):
        c0 = x0 * dv[:, 0]
        for x1 in range(bounds[1][0], bounds[1][1] + 1):
            c01 = c0 + x1 * dv[:, 1]
            ok = np.all(c23 + c01[None, :] >= -1, axis=1)
            if np.any(ok):
                for a2, a3 in zip(g2f[ok].tolist(), g3f[ok].tolist()):
                    if x0 == 0 and x1 == 0 and a2 == 0 and a3 == 0:
                        continue
                    # Re-verify in exact arbitrary-precision Python int
                    if all(
                        int(u[0]) * x0 + int(u[1]) * x1 + int(u[2]) * a2 + int(u[3]) * a3 >= -1
                        for u in dual_vertices_M
                    ):
                        pts_nz.append((int(x0), int(x1), int(a2), int(a3)))
    pts_nz.sort()
    pts_all = [(0, 0, 0, 0)] + pts_nz

    active: list[int] = []
    for idx in range(1, len(pts_all)):
        p = pts_all[idx]
        on_facets = sum(
            1
            for u in dual_vertices_M
            if int(u[0]) * p[0] + int(u[1]) * p[1] + int(u[2]) * p[2] + int(u[3]) * p[3] == -1
        )
        if on_facets >= 2:
            active.append(idx)
    return pts_all, active


def enumerate_dual_points_M(
    dual_vertices_M: list[list[int]],
    primal_pts_N: list[tuple[int, int, int, int]],
) -> list[tuple[int, int, int, int]]:
    """Enumerate all lattice points of the reflexive dual polytope Delta* in M."""
    # Vertices of Delta^circ suffice, using all primal_pts_N is exact and fast (<=160 pts)
    pn = np.array(primal_pts_N[1:], dtype=np.int64)
    lo = [min(int(v[k]) for v in dual_vertices_M) for k in range(4)]
    hi = [max(int(v[k]) for v in dual_vertices_M) for k in range(4)]
    out: list[tuple[int, int, int, int]] = []
    for m0 in range(lo[0], hi[0] + 1):
        for m1 in range(lo[1], hi[1] + 1):
            for m2 in range(lo[2], hi[2] + 1):
                for m3 in range(lo[3], hi[3] + 1):
                    if int(np.min(pn[:, 0] * m0 + pn[:, 1] * m1 + pn[:, 2] * m2 + pn[:, 3] * m3)) >= -1:
                        out.append((m0, m1, m2, m3))
    out.sort()
    return out


def identify_k3_apex_ray(
    pts: list[tuple[int, int, int, int]],
    active: list[int],
    o7_rays: list[int],
    dual_vertices_M: list[list[int]],
    target_ray: int,
) -> int:
    """Coordinate-independently identify the unique non-rigid K3 O7 divisor (l*(Theta*) > 0).

    For a primal ray v_r, its dual face is Theta*(v_r) = {m in Delta* : <m, v_r> = -1}.
    A lattice point m in Theta*(v_r) is strictly interior to Theta*(v_r) iff for every
    primal vertex/ray v_q not containing Theta*(v_r), <m, v_q> > -1 — equivalently,
    for a vertex v_r of Delta^circ (dual face is a 3d facet of Delta*), m lies in
    the relative interior iff <m, v_q> >= 0 for all active rays v_q != v_r that are
    vertices of Delta^circ (more directly, m is not on any other facet of Delta*
    other than <m, v_r> = -1).
    """
    dual_pts = enumerate_dual_points_M(dual_vertices_M, pts)
    # Find all primal vertices (rays on >= 4 linearly independent facets; or simply use all active rays:
    # dual_pts satisfy <m, v_q> >= -1 for all active q; a point m in Theta*(v_r) is strictly interior
    # to Theta*(v_r) iff <m, v_q> > -1 for every active q whose dual face strictly cuts Theta*(v_r),
    # i.e. every active q that does NOT vanish identically +1 on all of Theta*(v_r).)
    nonrigid_o7: list[int] = []
    for r in o7_rays:
        if r == target_ray:
            continue
        vr = pts[r]
        face_pts = [m for m in dual_pts if sum(m[k] * vr[k] for k in range(4)) == -1]
        if len(face_pts) <= 1:
            continue
        # Rays q whose hyperplane <m, v_q> = -1 does NOT contain the entire face Theta*(v_r)
        cutting_rays = [
            q
            for q in active
            if any(sum(m[k] * pts[q][k] for k in range(4)) > -1 for m in face_pts)
        ]
        interior_count = sum(
            1
            for m in face_pts
            if all(sum(m[k] * pts[q][k] for k in range(4)) > -1 for q in cutting_rays)
        )
        if interior_count > 0:
            nonrigid_o7.append(r)
    if len(nonrigid_o7) != 1:
        raise RuntimeError(f"Expected unique non-rigid K3 O7 ray with l*(Theta*)>0, got {nonrigid_o7}")
    return nonrigid_o7[0]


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


def _solve_rref_q(A: list[list[Fraction]], rhs: list[Fraction]) -> list[Fraction] | None:
    """Solve A x = rhs over exact Q assuming full column rank; return None if inconsistent/rank-deficient."""
    m = len(A)
    n = len(A[0]) if m else 0
    if n == 0:
        return [] if all(v == 0 for v in rhs) else None
    M = [list(A[r]) + [rhs[r]] for r in range(m)]
    piv_cols: list[int] = []
    row = 0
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

    Requires <m, v_r> <= 0 on all non_bulk rays so that:
      sum_{r in bulk, w_r > 0} (w_r * N_r) * (tau_r / N_r)
        = sum_{r in bulk, w_r < 0} (|w_r| * N_r) * (tau_r / N_r)
          + sum_{r in non_bulk} (|w_r|) * tau_r
       >= (sum_{r in bulk, w_r < 0} |w_r| * N_r) * min_{b in bulk} (tau_b / N_b),

    yielding exact rational lower bound R >= neg_N / pos_N across ALL FRSTs in K_ext.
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


def certify_primal_witness(
    pts: list[tuple[int, int, int, int]],
    active: list[int],
    rS: int,
    so8: list[int],
    e3: list[int],
    free_rays: list[int],
    R_star: Fraction,
    tau: dict[int, Fraction],
    basic_rays: list[int],
) -> dict[str, Any]:
    """Independently certify an exact-Fraction primal witness tau attaining R <= R_star at tau_S = 0."""
    if set(tau.keys()) != set(active):
        raise RuntimeError("Primal witness ray set mismatch with active rays")
    if tau[rS] != 0:
        raise RuntimeError(f"Expected tau_S == 0 on primal witness, got {tau[rS]}")
    for r in free_rays:
        if tau[r] < 0:
            raise RuntimeError(f"Negative free-ray volume on ray {r}: {tau[r]}")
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


def _build_exact_primal_witness(
    pts: list[tuple[int, int, int, int]],
    active: list[int],
    rS: int,
    so8: list[int],
    e3: list[int],
    free_rays: list[int],
    m_star: list[int],
    R_star_q: Fraction,
    x_s0: np.ndarray,
) -> dict[str, Any]:
    """Construct and certify an exact-Fraction primal witness on hyperplane <m*, v_r> = 0."""
    bulk = so8 + e3
    Ns = [6] * len(so8) + [1] * len(e3)
    n_b = len(bulk)

    tau_fixed: dict[int, Fraction] = {rS: Fraction(0)}
    # Candidates that can be basic (on <m*, v_r> == 0)
    cand_basic: list[tuple[int, Fraction, Fraction | None, float]] = []
    for i, r in enumerate(bulk):
        w = sum(m_star[k] * pts[r][k] for k in range(4))
        lb = Fraction(Ns[i])
        ub = Fraction(Ns[i]) * R_star_q
        val = float(x_s0[i])
        if w > 0:
            tau_fixed[r] = ub
        elif w < 0:
            tau_fixed[r] = lb
        else:
            if abs(val - float(lb)) < 1e-6:
                tau_fixed[r] = lb
            elif abs(val - float(ub)) < 1e-6:
                tau_fixed[r] = ub
            else:
                cand_basic.append((r, lb, ub, val))
    for j, r in enumerate(free_rays):
        w = sum(m_star[k] * pts[r][k] for k in range(4))
        val = float(x_s0[n_b + 1 + j])
        if w < 0 or val < 1e-6:
            tau_fixed[r] = Fraction(0)
        else:
            cand_basic.append((r, Fraction(0), None, val))

    # Try full cand_basic first; if rank-deficient (e.g. >3 rays on hyperplane), pick full-rank subset
    # pinning remaining candidates to their lb (0 for free rays, N_i for bulk).
    for subset_size in range(min(len(cand_basic), 4), -1, -1):
        for comb in itertools.combinations(range(len(cand_basic)), subset_size):
            comb_set = set(comb)
            tau_try = dict(tau_fixed)
            chosen: list[tuple[int, Fraction, Fraction | None, float]] = []
            for idx, item in enumerate(cand_basic):
                if idx in comb_set:
                    chosen.append(item)
                else:
                    tau_try[item[0]] = item[1]
            rhs_b = [-sum(Fraction(pts[r][k]) * tau_try[r] for r in tau_try) for k in range(4)]
            A_b = [[Fraction(pts[c[0]][k]) for c in chosen] for k in range(4)]
            sol_b = _solve_rref_q(A_b, rhs_b)
            if sol_b is None:
                continue
            ok = True
            for (r, lb, ub, _), val_q in zip(chosen, sol_b):
                if val_q < lb or (ub is not None and val_q > ub):
                    ok = False
                    break
                tau_try[r] = val_q
            if ok:
                return certify_primal_witness(
                    pts, active, rS, so8, e3, free_rays, R_star_q, tau_try, [c[0] for c in chosen]
                )
    raise RuntimeError(f"Exact primal witness construction failed (R*={R_star_q}, m*={m_star})")


def solve_strong_duality_spread(
    pts: list[tuple[int, int, int, int]],
    active: list[int],
    rS: int,
    so8: list[int],
    e3: list[int],
    free_rays: list[int],
    label: str,
) -> dict[str, Any]:
    """Solve & exact-Fraction-certify both primal and dual linear-equivalence spread LPs."""
    bulk = so8 + e3
    Ns = [6] * len(so8) + [1] * len(e3)
    n_b = len(bulk)
    non_bulk = [rS] + list(free_rays)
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
        raise RuntimeError(f"Primal LP (tau_S >= 0) failed on {label}: {res_free.message}")

    bounds_tauS0 = (
        [(float(Ns[i]), None) for i in range(n_b)]
        + [(0.0, 0.0)]
        + [(0.0, None)] * len(free_rays)
        + [(1.0, None)]
    )
    res_S0 = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds_tauS0, method="highs")
    if not res_S0.success:
        raise RuntimeError(f"Primal LP (tau_S == 0) failed on {label}: {res_S0.message}")

    # Certify universal dual m* (valid for all tau_S >= 0)
    dual_cert_free: dict[str, Any] | None = None
    if res_free.fun > 1.0 + 1e-9:
        dual_y = np.array(res_free.eqlin.marginals, dtype=float)
        for sign in (1.0, -1.0):
            cand_m = _rationalize_dual_m(sign * dual_y)
            cert = certify_dual_character(pts, cand_m, so8, e3, non_bulk)
            if cert["admissible_non_bulk_le_0"] and abs(cert["certified_ratio_float"] - float(res_free.fun)) < 1e-9:
                dual_cert_free = cert
                break
        if dual_cert_free is None:
            raise RuntimeError(f"Could not rationalize universal dual m* for {label} (R*={res_free.fun})")
        R_free_q = Fraction(dual_cert_free["certified_ratio_exact"])
    else:
        R_free_q = Fraction(1)

    # Certify contracted-boundary dual m*_S0 (valid for tau_S == 0)
    if abs(float(res_S0.fun) - float(res_free.fun)) < 1e-9:
        dual_cert_S0 = dual_cert_free
        R_S0_q = R_free_q
    else:
        dual_cert_S0 = None
        if res_S0.fun > 1.0 + 1e-9:
            dual_y0 = np.array(res_S0.eqlin.marginals, dtype=float)
            for sign in (1.0, -1.0):
                cand_m = _rationalize_dual_m(sign * dual_y0)
                cert = certify_dual_character(pts, cand_m, so8, e3, list(free_rays))
                if cert["admissible_non_bulk_le_0"] and abs(cert["certified_ratio_float"] - float(res_S0.fun)) < 1e-9:
                    dual_cert_S0 = cert
                    break
            if dual_cert_S0 is None:
                raise RuntimeError(f"Could not rationalize tau_S=0 dual m* for {label} (R*={res_S0.fun})")
            R_S0_q = Fraction(dual_cert_S0["certified_ratio_exact"])
        else:
            R_S0_q = Fraction(1)

    # Build exact-Fraction primal witness at tau_S == 0
    if R_S0_q > Fraction(1):
        assert dual_cert_S0 is not None
        primal_cert = _build_exact_primal_witness(
            pts, active, rS, so8, e3, free_rays, dual_cert_S0["m"], R_S0_q, res_S0.x
        )
    else:
        # Attains R = 1: solve linear-equivalence on free_rays directly at tau_bulk = N_b
        tau_q: dict[int, Fraction] = {rS: Fraction(0)}
        for r in so8:
            tau_q[r] = Fraction(6)
        for r in e3:
            tau_q[r] = Fraction(1)
        cand_free = [(r, Fraction(0), None, float(res_S0.x[n_b + 1 + j])) for j, r in enumerate(free_rays)]
        primal_cert = None
        for subset_size in range(min(len(cand_free), 4), -1, -1):
            for comb in itertools.combinations(range(len(cand_free)), subset_size):
                comb_set = set(comb)
                tau_try = dict(tau_q)
                chosen = [cand_free[i] for i in comb]
                for i, item in enumerate(cand_free):
                    if i not in comb_set:
                        tau_try[item[0]] = Fraction(0)
                rhs_b = [-sum(Fraction(pts[r][k]) * tau_try[r] for r in tau_try) for k in range(4)]
                A_b = [[Fraction(pts[c[0]][k]) for c in chosen] for k in range(4)]
                sol_b = _solve_rref_q(A_b, rhs_b)
                if sol_b is not None and all(v >= 0 for v in sol_b):
                    for c, v in zip(chosen, sol_b):
                        tau_try[c[0]] = v
                    primal_cert = certify_primal_witness(
                        pts, active, rS, so8, e3, free_rays, R_S0_q, tau_try, [c[0] for c in chosen]
                    )
                    break
            if primal_cert is not None:
                break
        if primal_cert is None:
            raise RuntimeError(f"Failed to construct R=1 exact primal witness on {label}")

    return {
        "lp_min_kklt_spread_tauS_ge_0": float(res_free.fun),
        "lp_min_kklt_spread_tauS_eq_0": float(res_S0.fun),
        "exact_min_kklt_spread_tauS_ge_0": str(R_free_q),
        "exact_min_kklt_spread_tauS_eq_0": str(R_S0_q),
        "exact_min_kklt_spread": str(R_S0_q),
        "tauS_ge_0_equals_tauS_eq_0": bool(R_free_q == R_S0_q),
        "triangulation_independent_obstructed": bool(R_S0_q > Fraction(1)),
        "exact_dual_certificate_tauS_ge_0": dual_cert_free,
        "exact_dual_certificate_tauS_eq_0": dual_cert_S0,
        "exact_primal_witness_tauS_eq_0": primal_cert,
    }


def analyze_b1c_mark(
    mark: dict[str, Any],
    champ_polytopes: dict[str, Any],
) -> dict[str, Any]:
    """Run exact strong primal-dual linear-equivalence audit on one B1c high-L Case I mark."""
    mark_id = str(mark["mark_id"])
    pid = str(mark["polytope_id"])
    s_type = str(mark["S_type"])
    rS = int(mark["target_ray"])
    star = [int(x) for x in mark["star_verts"]]
    pt = [int(x) for x in mark["parity_t"]]

    if mark.get("dual_vertices_M"):
        dual_verts = [[int(x) for x in row] for row in mark["dual_vertices_M"]]
    else:
        dual_verts = [[int(x) for x in row] for row in champ_polytopes[pid]["entry"]["raw_vertices"]]

    pts, active = enumerate_active_rays_from_dual(dual_verts)
    if mark.get("primal_points_N"):
        pinned_pts = [tuple(int(x) for x in row) for row in mark["primal_points_N"]]
        if pts != pinned_pts:
            raise RuntimeError(f"Reconstructed primal_points_N mismatch on {mark_id}")
    if mark.get("primal_active_indices"):
        pinned_act = [int(x) for x in mark["primal_active_indices"]]
        if active != pinned_act:
            raise RuntimeError(f"Reconstructed primal_active_indices mismatch on {mark_id}")

    if list(pts[rS]) != [int(x) for x in mark["target_ray_point"]]:
        raise RuntimeError(
            f"target_ray_point mismatch on {mark_id}: got {list(pts[rS])} vs {mark['target_ray_point']}"
        )

    o7_all = [r for r in active if all((pts[r][k] - pt[k]) % 2 == 0 for k in range(4))]
    pinned_o7 = sorted(int(x) for x in mark["o7_rays"])
    if sorted(o7_all) != pinned_o7:
        raise RuntimeError(f"O7 ray set mismatch on {mark_id}")

    k3 = identify_k3_apex_ray(pts, active, o7_all, dual_verts, rS)
    so8 = [r for r in o7_all if r != rS and r != k3]
    e3 = [r for r in active if r not in o7_all and r not in star and r != k3]
    comp = list(star) + [k3]
    bulk = so8 + e3

    if len(bulk) + 1 + len(comp) != len(active):
        raise RuntimeError(f"Active ray partition mismatch on {mark_id}")
    if len(so8) != int(mark["so8_condenser_count"]) or len(e3) != int(mark["e3_condenser_count"]):
        raise RuntimeError(
            f"Condenser count mismatch on {mark_id}: "
            f"got ({len(so8)}, {len(e3)}) vs pinned ({mark['so8_condenser_count']}, {mark['e3_condenser_count']})"
        )

    # Exact 4x4 forced companion solve for dP0 (len(comp) == 4)
    det_comp: int | None = None
    comp_61_str: list[str] | None = None
    comp_11_str: list[str] | None = None
    all_comp_61_nonneg: bool | None = None
    if len(comp) == 4:
        rhs_61 = [-(6 * sum(pts[r][k] for r in so8) + sum(pts[r][k] for r in e3)) for k in range(4)]
        rhs_11 = [-(sum(pts[r][k] for r in so8) + sum(pts[r][k] for r in e3)) for k in range(4)]
        det_comp, comp_61 = exact_solve_4x4([pts[r] for r in comp], rhs_61)
        _, comp_11 = exact_solve_4x4([pts[r] for r in comp], rhs_11)
        comp_61_str = [str(x) for x in comp_61]
        comp_11_str = [str(x) for x in comp_11]
        all_comp_61_nonneg = all(x >= 0 for x in comp_61)

    lp_full = solve_strong_duality_spread(pts, active, rS, so8, e3, comp, label=mark_id)

    rec: dict[str, Any] = {
        "mark_id": mark_id,
        "polytope_id": pid,
        "S_type": s_type,
        "h11": int(mark["h11"]),
        "h21": int(mark["h21"]),
        "chi": 2 * (int(mark["h11"]) - int(mark["h21"])),
        "target_ray": rS,
        "target_ray_point": list(pts[rS]),
        "star_verts": star,
        "k3_ray": k3,
        "k3_coord": list(pts[k3]),
        "primal_fan_sha256": str(mark["primal_fan_sha256"]),
        "parity_t": pt,
        "active_count": len(active),
        "so8_count": len(so8),
        "e3_count": len(e3),
        "bulk_count": len(bulk),
        "non_bulk_free_count": len(comp),
        "complementary_4x4_det": det_comp,
        "forced_comp_volumes_uniform_6_1_tauS0": comp_61_str,
        "forced_comp_volumes_equal_1_1_tauS0": comp_11_str,
        "uniform_6_1_feasible_in_linear_equiv_4x4": all_comp_61_nonneg,
        **lp_full,
    }

    # For KS_106_4_17 dP0 marks (with pinned cones), also run @voxel #9068 K3-disjoint 86-condenser sensitivity!
    if mark.get("primal_cones") and s_type == "dP0":
        cones = [tuple(int(x) for x in c) for c in mark["primal_cones"]]
        k3_neighbors = {r for c in cones if k3 in c for r in c if r != k3}
        e3_k3_hit = sorted(r for r in e3 if r in k3_neighbors)
        e3_k3_disj = sorted(r for r in e3 if r not in k3_neighbors)
        # Sensitivity: 86 K3-disjoint condensers in bulk, 19 K3-intersecting E3s unconstrained >= 0
        lp_86 = solve_strong_duality_spread(
            pts, active, rS, so8, e3_k3_disj, comp + e3_k3_hit, label=f"{mark_id}_k3_disjoint_86"
        )
        rec["k3_disjoint_86_sensitivity"] = {
            "e3_k3_disjoint_count": len(e3_k3_disj),
            "e3_k3_intersecting_count": len(e3_k3_hit),
            "e3_k3_intersecting_rays": e3_k3_hit,
            **lp_86,
        }

    return rec


def run_probe_m2a(lane_dir: Path = LANE_DIR, write_output: bool = True) -> dict[str, Any]:
    gate, audit, loaded = verify_and_load_all_pins()
    b1c = loaded["B1c_results"]
    champ = loaded["B1c_champion_polytopes"]["polytopes"]
    marks = b1c["P2_high_L_moritz_trilayer_screen"]["certified_case1_marks"]

    expected_ids = list(gate["all_high_L_marks_for_m2a_audit"])
    got_ids = [str(m["mark_id"]) for m in marks]
    if got_ids != expected_ids:
        raise RuntimeError(f"B1c mark list mismatch: got {got_ids} vs gate {expected_ids}")

    records = [analyze_b1c_mark(m, champ) for m in marks]

    dp0_records = [r for r in records if r["S_type"] == "dP0"]
    all_strong_duality = all(
        r["exact_primal_witness_tauS_eq_0"]["exact_strong_duality_certified"] for r in records
    )
    obstructed_count = sum(1 for r in records if r["triangulation_independent_obstructed"])
    ks106_dp0 = [r for r in records if r["polytope_id"] == "KS_106_4_17" and r["S_type"] == "dP0"]
    ks106_dp0_spreads = sorted({r["exact_min_kklt_spread"] for r in ks106_dp0})
    if len(ks106_dp0_spreads) != 1:
        raise RuntimeError(f"Expected identical KS_106_4_17 dP0 spreads across R19/R30, got {ks106_dp0_spreads}")
    ks106_r_star_q = Fraction(ks106_dp0_spreads[0])

    # Source KS_74_4_04 R* directly from pinned B8a D05 handoff snapshot (zero hardcoded literals, @torus #10212)
    b8a_headline = loaded["B8a_d05_handoff"]["all11_lin_equiv_summary"]["headline"]
    ks74_r11_str = str(b8a_headline["KS_74_4_04_R11_exact_spread"])
    ks74_r13_str = str(b8a_headline["KS_74_4_04_R13_exact_spread"])
    if ks74_r11_str != ks74_r13_str:
        raise RuntimeError(f"Pinned B8a R11/R13 spread mismatch: {ks74_r11_str} vs {ks74_r13_str}")
    ks74_r_star_q = Fraction(ks74_r11_str)
    spread_gain_q = ks74_r_star_q / ks106_r_star_q

    out = {
        "schema_version": "wave25-B8d-m2a-lin-equiv-all10-v1",
        "lane": gate["lane"],
        "frozen_design_gate_sha256": audit["task0_immutable_sha256"]["design_gate.json"],
        "b1c_results_sha256": audit["pinned_inputs"]["B1c_results"]["sha256"],
        "b1c_champion_polytopes_sha256": audit["pinned_inputs"]["B1c_champion_polytopes"]["sha256"],
        "total_marks_audited": len(records),
        "dp0_marks_count": len(dp0_records),
        "all_10_strong_duality_certified_over_Q": all_strong_duality,
        "triangulation_independent_obstructed_count": obstructed_count,
        "ks106_dp0_R_star_exact": ks106_dp0_spreads,
        "comparison_to_ks74_04_R_star_101_over_3": {
            "ks74_04_R_star": str(ks74_r_star_q),
            "ks106_17_R_star": str(ks106_r_star_q),
            "improvement_factor_exact": str(spread_gain_q),
            "improvement_factor_float": float(spread_gain_q),
        },
        "marks": records,
    }
    if write_output:
        res_dir = lane_dir / "results"
        res_dir.mkdir(parents=True, exist_ok=True)
        (res_dir / "m2a_lin_equiv_all10.json").write_text(strict_json_dumps(out), encoding="utf-8")
    return out


if __name__ == "__main__":
    out = run_probe_m2a()
    print(
        f"M2a COMPLETE: {out['total_marks_audited']}/10 marks audited, "
        f"strong_duality_Q={out['all_10_strong_duality_certified_over_Q']}, "
        f"obstructed={out['triangulation_independent_obstructed_count']}/10"
    )
    for r in out["marks"]:
        dm = r["exact_dual_certificate_tauS_eq_0"]
        m_str = str(dm["m"]) if dm else "None"
        k3s = r.get("k3_disjoint_86_sensitivity")
        k3_txt = f" | K3-disj-86 R*={k3s['exact_min_kklt_spread']} (m={k3s['exact_dual_certificate_tauS_eq_0']['m'] if k3s['exact_dual_certificate_tauS_eq_0'] else None})" if k3s else ""
        print(
            f"  {r['mark_id']:36s} {r['S_type']:3s} bulk={r['bulk_count']:3d} "
            f"R*(tauS>=0)={r['exact_min_kklt_spread_tauS_ge_0']:8s} "
            f"R*(tauS=0)={r['exact_min_kklt_spread_tauS_eq_0']:8s} "
            f"m*={m_str:16s} det4={str(r['complementary_4x4_det']):4s} "
            f"comp61={r['forced_comp_volumes_uniform_6_1_tauS0']}{k3_txt}"
        )
