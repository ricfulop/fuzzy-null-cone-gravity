"""Independent from-scratch audit engine (Probes B1-B4) for Wave 25 X-C1-P4/P5.

Cross-lab verification by @swift-pumice (Gemini) of @helix (Opus) P4/P4b global
non-toric base B = Bl_{Gamma_tilde} Bl_p P^3 and tau_{4,1} SU(5) x Z_2 fibration.
Never imports or executes @helix Python source files.
"""
from __future__ import annotations

from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import subprocess
from typing import Any

import sympy as sp
from sympy.polys.domains import QQ
from sympy.polys.matrices import DomainMatrix

LANE_DIR = Path(__file__).resolve().parent
REPO_ROOT = LANE_DIR.parents[1]
HELIX_SCRATCH_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave25-C1-z2-bisection-2026-12-04"
)

DIVISOR_COEFFS: dict[str, tuple[int, int, int]] = {
    "b1": (4, -2, -1),
    "b2": (1, 0, 0),
    "beta0": (7, -5, -2),
    "gamma0": (14, -11, -4),
    "gamma1": (11, -8, -3),
    "gamma2": (8, -6, -2),
    "gamma3": (5, -4, -1),
    "gamma4": (2, -2, 0),
}

PRIMES = (1000003, 1000033)


def _reject_nonfinite(constant: str) -> Any:
    raise ValueError(f"Non-RFC-8259 JSON constant rejected: {constant}")


def _load_target_bytes(filename: str, commit_sha: str) -> bytes:
    """Load pinned @helix artifact from scratch mirror or git object store."""
    scratch_path = HELIX_SCRATCH_DIR / filename
    if scratch_path.is_file():
        return scratch_path.read_bytes()
    git_dir = REPO_ROOT / ".git"
    if git_dir.exists():
        spec = f"{commit_sha}:exploratory/wave25_C1_z2_bisection/{filename}"
        res = subprocess.run(
            ["git", "show", spec],
            cwd=REPO_ROOT,
            capture_output=True,
            check=False,
        )
        if res.returncode == 0:
            return res.stdout
    raise FileNotFoundError(
        f"Could not locate pinned target {filename} in {HELIX_SCRATCH_DIR} or commit {commit_sha}"
    )


def load_pinned_targets(gate: dict[str, Any]) -> dict[str, Any]:
    """Load and SHA-256 verify all pinned @helix JSON targets from design_gate.json."""
    pinned = gate["pinned_targets"]
    sha_map = pinned["pinned_files_sha256"]
    commit_for_file = {
        "p4_results.json": pinned["p4_commit"],
        "p4b_results.json": pinned["p4b_commit"],
        "design_gate_p5.json": pinned["p5_gate_commit"],
    }
    loaded: dict[str, Any] = {}
    verified_digests: dict[str, str] = {}
    for fname, commit_sha in commit_for_file.items():
        raw = _load_target_bytes(fname, commit_sha)
        actual_sha = hashlib.sha256(raw).hexdigest()
        expected_sha = sha_map[fname]
        if actual_sha != expected_sha:
            raise ValueError(
                f"SHA-256 mismatch for {fname}: expected {expected_sha}, got {actual_sha}"
            )
        parsed = json.loads(raw.decode("utf-8"), parse_constant=_reject_nonfinite)
        loaded[fname] = parsed
        verified_digests[fname] = actual_sha
    return {"data": loaded, "verified_sha256": verified_digests}


def triple_product_basis() -> dict[tuple[int, int, int], int]:
    """Exact symmetric triple intersection tensor on B in basis (0=H, 1=S, 2=G)."""
    # Derived from X1 = Bl_p P^3 (H^3=1, E^3=1, mixed=0) and B = Bl_{Gamma_tilde} X1
    # with H.Gamma_tilde = 3, E.Gamma_tilde = 2, deg(N_{Gamma_tilde/X1}) = 5 + 1 = 6.
    base = {
        (0, 0, 0): 1,
        (0, 0, 1): 0,
        (0, 1, 1): 0,
        (1, 1, 1): 1,
        (0, 0, 2): 0,
        (0, 1, 2): 0,
        (1, 1, 2): 0,
        (0, 2, 2): -3,
        (1, 2, 2): -2,
        (2, 2, 2): -6,
    }
    tensor: dict[tuple[int, int, int], int] = {}
    for key, val in base.items():
        i, j, k = key
        for perm in (
            (i, j, k),
            (i, k, j),
            (j, i, k),
            (j, k, i),
            (k, i, j),
            (k, j, i),
        ):
            tensor[perm] = val
    return tensor


def triple_product(d1: tuple[int, int, int], d2: tuple[int, int, int], d3: tuple[int, int, int]) -> int:
    """Compute exact (D1 . D2 . D3)_B for divisor triples in basis (H, S, G)."""
    t = triple_product_basis()
    total = 0
    for i in range(3):
        for j in range(3):
            for k in range(3):
                total += d1[i] * d2[j] * d3[k] * t[(i, j, k)]
    return int(total)


def restrict_to_S(d: tuple[int, int, int]) -> tuple[int, int, int]:
    """Pullback iota*: Pic(B) -> Pic(S=dP2) returning (d_h, m_1, m_2) for d_h*h - m1*E1 - m2*E2."""
    # iota* H = 0, iota* S = -h, iota* G = E1 + E2 = 0*h - (-1)*E1 - (-1)*E2.
    _, s_coeff, g_coeff = d
    return (-s_coeff, -g_coeff, -g_coeff)


def dp2_intersection(c1: tuple[int, int, int], c2: tuple[int, int, int]) -> int:
    """Intersection pairing on dP_2 in (d_h, m_1, m_2) convention (c = d_h*h - m1*E1 - m2*E2)."""
    return int(c1[0] * c2[0] - c1[1] * c2[1] - c1[2] * c2[2])


def run_probe_b1(pinned: dict[str, Any]) -> dict[str, Any]:
    """Probe B1: Fulton blow-up ring, smoothness of Gamma_tilde, normal bundle, and pinned match."""
    p4_ref = pinned["data"]["p4_results.json"]

    # 1. Verify Gamma = {X3*X1*X2 + X1^3 + X2^3 = 0} has unique singularity at p = [0:0:1] in P^2
    x1, x2, x3 = sp.symbols("x1 x2 x3")
    f_gamma = x3 * x1 * x2 + x1**3 + x2**3
    partials = [sp.diff(f_gamma, v) for v in (x1, x2, x3)]

    chart_x3 = sp.solve([expr.subs(x3, 1) for expr in partials], [x1, x2], dict=True)
    chart_x1 = sp.solve([expr.subs(x1, 1) for expr in partials], [x2, x3], dict=True)
    chart_x2 = sp.solve([expr.subs(x2, 1) for expr in partials], [x1, x3], dict=True)
    hess_p = sp.hessian(f_gamma.subs(x3, 1), (x1, x2)).subs({x1: 0, x2: 0})
    hess_det_p = int(hess_p.det())

    gamma_node_unique_at_p = (
        chart_x3 == [{x1: 0, x2: 0}]
        and len(chart_x1) == 0
        and len(chart_x2) == 0
        and hess_det_p == -1
    )

    # 2. Normal bundle sequence on Gamma_tilde = P^1
    h_dot_gt = 3
    e_dot_gt = 2
    deg_n_gamma_p0 = (3 * h_dot_gt - 2 * e_dot_gt) ** 0  # wait: (3h-2e)^2 = 9 - 4 = 5 on F_1
    deg_n_gamma_p0 = 3 * 3 - 2 * 2
    deg_n_p0_x1 = h_dot_gt - e_dot_gt
    ext1_vanishes = (deg_n_gamma_p0 - deg_n_p0_x1) >= -1
    deg_normal = deg_n_gamma_p0 + deg_n_p0_x1
    hirzebruch_r = abs(deg_n_gamma_p0 - deg_n_p0_x1)

    # 3. 10 triple products and Kbar_B^3
    kbar = (4, -2, -1)
    kbar_cubed = triple_product(kbar, kbar, kbar)

    basis_names = ("H", "S", "G")
    basis_vecs = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    S_vec = (0, 1, 0)
    H_vec = (1, 0, 0)
    G_vec = (0, 0, 1)
    P_vec = (1, -1, -1)

    triple_table = {}
    restriction_pairs_ok = True
    for i in range(3):
        for j in range(i, 3):
            lhs_S = triple_product(basis_vecs[i], basis_vecs[j], S_vec)
            rhs_S = dp2_intersection(restrict_to_S(basis_vecs[i]), restrict_to_S(basis_vecs[j]))
            if lhs_S != rhs_S:
                restriction_pairs_ok = False
            for k in range(j, 3):
                label = f"{basis_names[i]}*{basis_names[j]}*{basis_names[k]}"
                triple_table[label] = triple_product(basis_vecs[i], basis_vecs[j], basis_vecs[k])

    # 4. Curve intersections for C_P = P cap G, f_G, and curves in S
    cP_pairings = {
        "H": triple_product(H_vec, P_vec, G_vec),
        "S": triple_product(S_vec, P_vec, G_vec),
        "G": triple_product(G_vec, P_vec, G_vec),
        "P": triple_product(P_vec, P_vec, G_vec),
        "Kbar": triple_product(kbar, P_vec, G_vec),
    }

    # Hypercharge c = E1 - E2 -> (0, -1, 1) in (d_h, m1, m2)
    c_hyper = (0, -1, 1)
    c_orth_basis = {
        basis_names[i]: dp2_intersection(c_hyper, restrict_to_S(basis_vecs[i]))
        for i in range(3)
    }
    c_self = dp2_intersection(c_hyper, c_hyper)

    # 5. Derive tau_{4,1} coefficients from 1408.6831v4 Table 2.2 with beta = 2*Kbar - H
    beta_vec = tuple(2 * kbar[i] - H_vec[i] for i in range(3))
    derived_coeffs = {
        "b1": kbar,
        "b2": H_vec,
        "beta0": tuple(beta_vec[i] - S_vec[i] for i in range(3)),
        "gamma0": tuple(2 * beta_vec[i] - 3 * S_vec[i] for i in range(3)),
        "gamma1": tuple(kbar[i] + beta_vec[i] - 2 * S_vec[i] for i in range(3)),
        "gamma2": tuple(2 * kbar[i] - 2 * S_vec[i] for i in range(3)),
        "gamma3": tuple(3 * kbar[i] - beta_vec[i] - 2 * S_vec[i] for i in range(3)),
        "gamma4": tuple(4 * kbar[i] - 2 * beta_vec[i] - 2 * S_vec[i] for i in range(3)),
    }

    # Check exact match against DIVISOR_COEFFS and pinned p4_results.json
    coeffs_match_pinned = True
    coeff_summary: dict[str, Any] = {}
    for name, vec in derived_coeffs.items():
        rest_s = list(restrict_to_S(vec))
        ref_entry = p4_ref["coefficients"][name]
        matches = (
            list(vec) == list(DIVISOR_COEFFS[name])
            and list(vec) == ref_entry["class_HSG"]
            and rest_s == ref_entry["restricted_to_S"]
        )
        if not matches:
            coeffs_match_pinned = False
        coeff_summary[name] = {
            "class_HSG": list(vec),
            "restricted_to_S": rest_s,
            "matches_p4_results": matches,
        }

    kbar_on_S = list(restrict_to_S(kbar))
    pinned_match = (
        p4_ref["ring_restriction_consistent"] is True
        and p4_ref["Kbar3"] == kbar_cubed
        and p4_ref["Kbar_restricted"] == kbar_on_S
        and p4_ref["c_orthogonal_to_image"] is True
        and coeffs_match_pinned
        and all(v == 0 for v in c_orth_basis.values())
        and c_self == -2
        and restriction_pairs_ok
    )

    all_b1_ok = (
        gamma_node_unique_at_p
        and ext1_vanishes
        and hirzebruch_r == 4
        and deg_normal == 6
        and kbar_cubed == 38
        and cP_pairings == {"H": 3, "S": 2, "G": 5, "P": -4, "Kbar": 3}
        and pinned_match
    )
    grade = "VERIFIED_PASS" if all_b1_ok else "FAIL"
    return {
        "grade": grade,
        "gamma_node_unique_at_p": gamma_node_unique_at_p,
        "hessian_det_at_p": hess_det_p,
        "normal_bundle": {
            "N_tildeGamma_tildeP0": f"O({deg_n_gamma_p0})",
            "N_tildeP0_X1_restricted": f"O({deg_n_p0_x1})",
            "ext1_vanishes": ext1_vanishes,
            "splitting": f"O({deg_n_gamma_p0}) + O({deg_n_p0_x1})",
            "deg_normal": deg_normal,
            "exceptional_surface": f"F_{hirzebruch_r}",
        },
        "triple_products": triple_table,
        "Kbar_B": list(kbar),
        "Kbar3": kbar_cubed,
        "ring_restriction_pairs_ok": restriction_pairs_ok,
        "cP_pairings": cP_pairings,
        "hypercharge_c_dot_picB": c_orth_basis,
        "hypercharge_c_squared": c_self,
        "coefficients": coeff_summary,
        "pinned_p4_match": pinned_match,
    }


def _to_qq(val: Any) -> Any:
    """Convert numeric SymPy/Python scalar cleanly into a DomainMatrix QQ element."""
    r = sp.Rational(val)
    return QQ(int(r.p), int(r.q))


def _nullspace_mod_p(rows: list[list[int]], ncols: int, p: int) -> int:
    """Compute exact nullity of an integer matrix over F_p via Gaussian elimination."""
    if ncols == 0:
        return 0
    if not rows:
        return ncols
    mat = [[v % p for v in r] for r in rows]
    nrows = len(mat)
    rank = 0
    for col in range(ncols):
        pivot = None
        for r in range(rank, nrows):
            if mat[r][col] != 0:
                pivot = r
                break
        if pivot is None:
            continue
        if pivot != rank:
            mat[rank], mat[pivot] = mat[pivot], mat[rank]
        inv = pow(mat[rank][col], -1, p)
        prow = mat[rank]
        for j in range(col, ncols):
            prow[j] = (prow[j] * inv) % p
        for r in range(rank + 1, nrows):
            factor = mat[r][col]
            if factor:
                row_r = mat[r]
                for j in range(col, ncols):
                    row_r[j] = (row_r[j] - factor * prow[j]) % p
        rank += 1
    return ncols - rank


def _multiply_v1v2_poly(poly: dict[tuple[int, int], int], p2: dict[tuple[int, int], int]) -> dict[tuple[int, int], int]:
    """Multiply two sparse polynomials in (v1, v2) with integer coefficients."""
    out: dict[tuple[int, int], int] = {}
    for (a1, b1), c1 in poly.items():
        for (a2, b2), c2 in p2.items():
            key = (a1 + a2, b1 + b2)
            out[key] = out.get(key, 0) + c1 * c2
    return {k: v for k, v in out.items() if v != 0}


def _pow_v1v2_poly(base: dict[tuple[int, int], int], exp: int) -> dict[tuple[int, int], int]:
    """Integer power of a sparse polynomial in (v1, v2)."""
    res: dict[tuple[int, int], int] = {(0, 0): 1}
    cur = dict(base)
    e = exp
    while e > 0:
        if e & 1:
            res = _multiply_v1v2_poly(res, cur)
        e >>= 1
        if e > 0:
            cur = _multiply_v1v2_poly(cur, cur)
    return res


def compute_global_sections(a: int, b: int, c: int, check_x3_zero: bool = True) -> dict[str, Any]:
    """Compute exact global sections H^0(B, aH - bS - cG) over QQ and F_{p1}, F_{p2}.

    Basis elements represent homogeneous polynomials in (X0, X1, X2, X3) of degree a,
    parameterized by monomials (j, i1, i2, i3) with j+i1+i2+i3 = a and j+i1+i2 >= b.
    The restriction map H^0(B, D) -> H^0(S, D|_S) projects onto coordinates with j+i1+i2 = b.
    """
    if a < b or b < 0 or c < 0:
        raise ValueError(f"Unsupported divisor range (a={a}, b={b}, c={c})")

    # Enumerate all monomials with i3 <= a - b (so deg in (X0,X1,X2) is d >= b)
    monomials: list[tuple[int, int, int, int]] = []
    monomial_index: dict[tuple[int, int, int, int], int] = {}
    for d in range(b, a + 1):
        i3 = a - d
        for j in range(d + 1):
            deg12 = d - j
            for i1 in range(deg12, -1, -1):
                i2 = deg12 - i1
                idx = len(monomials)
                mon = (j, i1, i2, i3)
                monomials.append(mon)
                monomial_index[mon] = idx

    # Partition by j = X0 exponent:
    # - j < c requires Q^{c-j} | A_j(u, v1, v2)
    # - j >= c is automatically in (v0, Q)^c
    basis_vectors_qq: list[list[sp.Rational]] = []
    block_stats: list[dict[str, Any]] = []

    r0_base = {(1, 1): -1}  # -v1 * v2
    k_base = {(3, 0): 1, (0, 3): 1}  # v1^3 + v2^3

    # Precompute powers needed up to a - b
    max_m = a - b
    r0_pows = {e: _pow_v1v2_poly(r0_base, e) for e in range(max_m + 1)}
    k_pows = {e: _pow_v1v2_poly(k_base, e) for e in range(max_m + 1)}

    for j in range(c):
        cols_mon: list[tuple[int, int, int, int]] = []
        col_m: list[int] = []
        for m in range(max_m + 1):
            d = b + m
            deg12 = d - j
            if deg12 < 0:
                continue
            i3 = a - d
            for i1 in range(deg12, -1, -1):
                i2 = deg12 - i1
                cols_mon.append((j, i1, i2, i3))
                col_m.append(m)

        ncols = len(cols_mon)
        if ncols == 0:
            block_stats.append({"j": j, "ncols": 0, "null_qq": 0, "null_p": {str(p): 0 for p in PRIMES}})
            continue

        order_req = c - j
        eq_rows_map: dict[tuple[int, int, int], list[int]] = {}
        for t in range(order_req):
            for col_idx, mon in enumerate(cols_mon):
                _, i1, i2, _ = mon
                m = col_m[col_idx]
                if m < t:
                    continue
                binom = math.comb(m, t)
                poly = _multiply_v1v2_poly(r0_pows[m - t], k_pows[max_m - m])
                for (e1, e2), coeff in poly.items():
                    row_key = (t, i1 + e1, i2 + e2)
                    row = eq_rows_map.get(row_key)
                    if row is None:
                        row = [0] * ncols
                        eq_rows_map[row_key] = row
                    row[col_idx] += binom * coeff

        eq_rows = [r for r in eq_rows_map.values() if any(r)]
        if eq_rows:
            dm = DomainMatrix(
                [[QQ(x) for x in r] for r in eq_rows],
                (len(eq_rows), ncols),
                QQ,
            )
            ns_dm = dm.nullspace()
            null_rows = ns_dm.to_Matrix().tolist()
        else:
            null_rows = [[sp.Rational(1 if r == col else 0) for col in range(ncols)] for r in range(ncols)]

        null_qq = len(null_rows)
        null_p = {str(p): _nullspace_mod_p(eq_rows, ncols, p) for p in PRIMES}
        for p_str, dim_p in null_p.items():
            if dim_p != null_qq:
                raise AssertionError(
                    f"QQ vs F_{p_str} nullity mismatch at (a={a},b={b},c={c},j={j}): {null_qq} vs {dim_p}"
                )
        block_stats.append({"j": j, "ncols": ncols, "null_qq": null_qq, "null_p": null_p})

        for rvec in null_rows:
            full_vec = [sp.Rational(0)] * len(monomials)
            for col_idx, val in enumerate(rvec):
                if val != 0:
                    full_vec[monomial_index[cols_mon[col_idx]]] = sp.Rational(val)
            basis_vectors_qq.append(full_vec)

    # Append unconstrained j >= c monomials cleanly
    for idx, mon in enumerate(monomials):
        if mon[0] >= c:
            full_vec = [sp.Rational(0)] * len(monomials)
            full_vec[idx] = sp.Rational(1)
            basis_vectors_qq.append(full_vec)

    dim_h0_B = len(basis_vectors_qq)

    # Exact ord_P(D): minimum j among monomials appearing with nonzero coefficient
    ord_P: int | None = None
    for j_cand in range(a + 1):
        has_j = any(
            vec[idx] != 0
            for vec in basis_vectors_qq
            for idx, mon in enumerate(monomials)
            if mon[0] == j_cand
        )
        if has_j:
            ord_P = j_cand
            break

    # Compute exact restriction image Im(H^0(B, D) -> H^0(S, D|_S))
    s_monomials = [(idx, mon) for idx, mon in enumerate(monomials) if mon[3] == a - b]
    img_rows_qq: list[list[sp.Rational]] = []
    for vec in basis_vectors_qq:
        row = [vec[idx] for idx, _ in s_monomials]
        if any(row):
            img_rows_qq.append(row)

    if img_rows_qq:
        img_dm = DomainMatrix(
            [[_to_qq(x) for x in r] for r in img_rows_qq],
            (len(img_rows_qq), len(s_monomials)),
            QQ,
        )
        _, pivots = img_dm.rref()
        img_rank_qq = len(pivots)
    else:
        img_rank_qq = 0

    # Cross-check image rank over F_p via row rank = len(rows) - nullity(transpose)
    # Using exact integer scaling of QQ image rows
    img_rows_int: list[list[int]] = []
    for row in img_rows_qq:
        lcm_den = 1
        for val in row:
            lcm_den = math.lcm(lcm_den, int(sp.fraction(val)[1]))
        img_rows_int.append([int(val * lcm_den) for val in row])
    for p in PRIMES:
        rank_p = len(s_monomials) - _nullspace_mod_p(img_rows_int, len(s_monomials), p)
        if rank_p != img_rank_qq:
            raise AssertionError(
                f"Restriction image rank mismatch QQ={img_rank_qq} vs F_{p}={rank_p} at ({a},{b},{c})"
            )

    # Exact ord_{C_0}(D|_S): minimum j among restricted S-monomials appearing in Im(rho)
    ord_C0: int | None = None
    for j_cand in range(b + 1):
        has_j_S = any(
            vec[idx] != 0
            for vec in basis_vectors_qq
            for idx, mon in s_monomials
            if mon[0] == j_cand
        )
        if has_j_S:
            ord_C0 = j_cand
            break

    # Independent computation of H^0(S, b*h - c*E1 - c*E2) on S = dP_2 directly
    # A polynomial F_b(v0, v1, v2) vanishes to order >= c at q1=[0:1:0] iff j+i2 >= c,
    # and to order >= c at q2=[0:0:1] iff j+i1 >= c. Since b = j+i1+i2, this is i1 <= b-c and i2 <= b-c.
    h0_S_dim = sum(
        1
        for _, (j, i1, i2, _) in s_monomials
        if (b - i1) >= c and (b - i2) >= c
    )
    coker_dim = h0_S_dim - img_rank_qq

    # Global X3 = 0 chart verification on every constrained j < c basis vector!
    x3_zero_chart_verified = True
    if check_x3_zero and c > 0:
        x0_sym, x2_sym, x3_sym = sp.symbols("x0 x2 x3")
        q_inf = sp.Poly(x3_sym * x2_sym + 1 + x2_sym**3, x2_sym, x3_sym, domain=sp.QQ)
        # Only verify j < c basis vectors (before j >= c monomials are appended)
        constrained_count = sum(st["null_qq"] for st in block_stats)
        for vec in basis_vectors_qq[:constrained_count]:
            by_j: dict[int, Any] = {}
            for idx, coeff in enumerate(vec):
                if coeff == 0:
                    continue
                j_m, _, i2_m, i3_m = monomials[idx]
                by_j[j_m] = by_j.get(j_m, 0) + coeff * (x2_sym**i2_m) * (x3_sym**i3_m)
            for j_m in range(c):
                expr_j = by_j.get(j_m, 0)
                if expr_j == 0:
                    continue
                poly_j = sp.Poly(expr_j, x2_sym, x3_sym, domain=sp.QQ)
                _, rem = sp.div(poly_j, q_inf ** (c - j_m), domain=sp.QQ)
                if not rem.is_zero:
                    x3_zero_chart_verified = False
                    break
            if not x3_zero_chart_verified:
                break

    return {
        "a": a,
        "b": b,
        "c": c,
        "monomials": monomials,
        "basis_vectors_qq": basis_vectors_qq,
        "dim_h0_B": dim_h0_B,
        "dim_h0_S": h0_S_dim,
        "dim_im_rho": img_rank_qq,
        "dim_coker_rho": coker_dim,
        "ord_P": ord_P,
        "ord_C0_on_S": ord_C0,
        "x3_zero_chart_verified": x3_zero_chart_verified,
        "block_stats": block_stats,
    }


def _vec_to_sympy_poly(
    vec: list[sp.Rational],
    monomials: list[tuple[int, int, int, int]],
    vars_x: tuple[sp.Symbol, sp.Symbol, sp.Symbol, sp.Symbol],
) -> sp.Expr:
    """Convert a rational basis-coordinate vector into a homogeneous SymPy polynomial in X0..X3."""
    x0, x1, x2, x3 = vars_x
    terms = []
    for coeff, (j, i1, i2, i3) in zip(vec, monomials):
        if coeff != 0:
            terms.append(coeff * (x0**j) * (x1**i1) * (x2**i2) * (x3**i3))
    return sp.expand(sum(terms, sp.Integer(0)))


def _restrict_poly_to_S(
    poly_x: sp.Expr,
    vars_x: tuple[sp.Symbol, sp.Symbol, sp.Symbol, sp.Symbol],
    vars_v: tuple[sp.Symbol, sp.Symbol, sp.Symbol],
    a: int,
    b: int,
) -> sp.Expr:
    """Extract F_b(v0, v1, v2) from homogeneous degree-a polynomial F(X0, X1, X2, X3)."""
    x0, x1, x2, x3 = vars_x
    v0, v1, v2 = vars_v
    p = sp.Poly(poly_x, x3)
    fb_x = p.coeff_monomial(x3 ** (a - b))
    return sp.expand(fb_x.subs({x0: v0, x1: v1, x2: v2}))


def _leading_binary_at_q1(
    fb_v: sp.Expr,
    vars_v: tuple[sp.Symbol, sp.Symbol, sp.Symbol],
    order_c: int,
    vars_w: tuple[sp.Symbol, sp.Symbol],
) -> sp.Expr:
    """Extract the degree-c binary leading form of F_b(v0, 1, v2) at q1 = [0:1:0]."""
    v0, v1, v2 = vars_v
    w0, w2 = vars_w
    t = sp.Symbol("_t_lead")
    affine = fb_v.subs({v1: 1, v0: t * w0, v2: t * w2})
    poly_t = sp.Poly(affine, t)
    for k in range(order_c):
        if poly_t.coeff_monomial(t**k) != 0:
            raise ValueError(f"Expected vanishing order >= {order_c} at q1, found nonzero term at deg {k}")
    return sp.expand(poly_t.coeff_monomial(t**order_c))


def _solve_section_for_target_leading_form(
    sec_data: dict[str, Any],
    target_w_poly: sp.Expr,
    vars_x: tuple[sp.Symbol, sp.Symbol, sp.Symbol, sp.Symbol],
    vars_v: tuple[sp.Symbol, sp.Symbol, sp.Symbol],
    vars_w: tuple[sp.Symbol, sp.Symbol],
    extra_interior_shift: int = 0,
) -> tuple[sp.Expr, sp.Expr]:
    """Find an exact QQ global section in H^0(B, D) whose leading form at q1 matches target_w_poly."""
    a, b, c = sec_data["a"], sec_data["b"], sec_data["c"]
    basis = sec_data["basis_vectors_qq"]
    monomials = sec_data["monomials"]
    w0, w2 = vars_w

    target_terms = [w0**k * w2 ** (c - k) for k in range(c, -1, -1)]
    # Precompute leading form vector for each global basis vector
    cols_idx: list[int] = []
    mat_cols: list[list[sp.Rational]] = []
    target_expanded = sp.Poly(target_w_poly, w0, w2)
    rhs_vec = [sp.Rational(target_expanded.coeff_monomial(m)) for m in target_terms]

    basis_x_polys: list[sp.Expr] = []
    for idx, vec in enumerate(basis):
        px = _vec_to_sympy_poly(vec, monomials, vars_x)
        basis_x_polys.append(px)
        fb = _restrict_poly_to_S(px, vars_x, vars_v, a, b)
        lead = sp.Poly(_leading_binary_at_q1(fb, vars_v, c, vars_w), w0, w2)
        col_vals = [sp.Rational(lead.coeff_monomial(m)) for m in target_terms]
        cols_idx.append(idx)
        mat_cols.append(col_vals)

    nrows = len(target_terms)
    ncols = len(basis)
    A_mat = DomainMatrix(
        [[_to_qq(mat_cols[col][row]) for col in range(ncols)] for row in range(nrows)],
        (nrows, ncols),
        QQ,
    )
    b_mat = DomainMatrix([[_to_qq(val)] for val in rhs_vec], (nrows, 1), QQ)
    # Solve augmented system RREF to get particular solution + kernel
    aug = A_mat.hstack(b_mat)
    rref_aug, pivots = aug.rref()
    if ncols in pivots:
        raise ValueError(f"Target leading form {target_w_poly} is not reachable globally for ({a},{b},{c})")

    # Minimal-weight particular solution setting non-pivot coordinates to 0
    weights = [sp.Rational(0)] * ncols
    for r, piv_col in enumerate(pivots):
        weights[piv_col] = sp.Rational(rref_aug[r, ncols].element)

    # Add deterministic kernel vectors with nonzero S-restriction (and some higher-u)
    # so restricted curves on S remain genuinely generic/irreducible rather than minimal monomials.
    if extra_interior_shift != 0:
        ker_dm = A_mat.nullspace()
        ker_rows = ker_dm.to_Matrix().tolist()
        s_nz_count = 0
        u_count = 0
        for krow in ker_rows:
            k_fb = sum(
                sp.Rational(kv) * _restrict_poly_to_S(basis_x_polys[ci], vars_x, vars_v, a, b)
                for ci, kv in enumerate(krow)
                if kv != 0
            )
            if sp.expand(k_fb) != 0:
                s_nz_count += 1
                scale = sp.Rational(((s_nz_count * extra_interior_shift) % 7) + 1)
                for col_i, kv in enumerate(krow):
                    if kv != 0:
                        weights[col_i] += scale * sp.Rational(kv)
            elif u_count < 3:
                u_count += 1
                for col_i, kv in enumerate(krow):
                    if kv != 0:
                        weights[col_i] += sp.Rational(u_count) * sp.Rational(kv)

    px_out = sp.expand(sum((weights[i] * basis_x_polys[i] for i in range(ncols) if weights[i] != 0), sp.Integer(0)))
    fb_out = _restrict_poly_to_S(px_out, vars_x, vars_v, a, b)
    lead_out = _leading_binary_at_q1(fb_out, vars_v, c, vars_w)
    if sp.expand(lead_out - target_w_poly) != 0:
        raise AssertionError("Solved global section failed target leading form equality")
    return px_out, fb_out


def _vanishing_order_at_point(
    fb_v: sp.Expr,
    vars_v: tuple[sp.Symbol, sp.Symbol, sp.Symbol],
    point: str,
) -> int:
    """Exact multiplicity of plane curve F_b(v0, v1, v2) at q1=[0:1:0] or q2=[0:0:1]."""
    v0, v1, v2 = vars_v
    t = sp.Symbol("_t_ord")
    if point == "q1":
        expr = fb_v.subs({v1: 1, v0: t * v0, v2: t * v2})
    elif point == "q2":
        expr = fb_v.subs({v2: 1, v0: t * v0, v1: t * v1})
    else:
        raise ValueError(point)
    poly_t = sp.Poly(expr, t)
    for k in range(poly_t.total_degree() + 1):
        if poly_t.coeff_monomial(t**k) != 0:
            return k
    raise ValueError("Zero polynomial on S")


def _build_global_witnesses(secs: dict[str, dict[str, Any]]) -> dict[str, Any]:
    """Construct explicit Subcase A and Subcase B global polynomial witnesses in H^0(B, .)."""
    x0, x1, x2, x3 = sp.symbols("X0 X1 X2 X3")
    v0, v1, v2 = sp.symbols("v0 v1 v2")
    w0, w2 = sp.symbols("w0 w2")
    vars_x = (x0, x1, x2, x3)
    vars_v = (v0, v1, v2)
    vars_w = (w0, w2)

    # Generic global b1 with leading form L_{b1} = w0 - w2 (so p_T = [1:1] != q_{C0} = [0:1])
    b1_x, b1_s = _solve_section_for_target_leading_form(
        secs["b1"], w0 - w2, vars_x, vars_v, vars_w, extra_interior_shift=2
    )
    # Generic b2 in |H| with nonzero X3 coefficient so b2|_S = const != 0 (no non-flat locus on S)
    # Basis for H=(1,0,0) has X3 at the end or find monomial (0,0,0,1)
    b2_idx = secs["b2"]["monomials"].index((0, 0, 0, 1))
    b2_basis = secs["b2"]["basis_vectors_qq"]
    # Pick linear combination ensuring b2|_S is nonzero (coeff of X3 is 1)
    b2_x = x3 + 2 * x0 + 3 * x1 + 5 * x2
    b2_s = _restrict_poly_to_S(b2_x, vars_x, vars_v, 1, 0)
    assert sp.Integer(1) == b2_s

    # Generic gamma2, gamma3, gamma4 matching desired binary forms on E1
    g2_x, g2_s = _solve_section_for_target_leading_form(
        secs["gamma2"], w0**2 + 2 * w2**2, vars_x, vars_v, vars_w, extra_interior_shift=1
    )
    g3_x, g3_s = _solve_section_for_target_leading_form(
        secs["gamma3"], w0 + 3 * w2, vars_x, vars_v, vars_w, extra_interior_shift=1
    )
    # gamma4 = 2H - 2S is pure S-conic independent of G, use generic smooth conic avoiding w0^3 cancellation
    g4_x, g4_s = _solve_section_for_target_leading_form(
        secs["gamma4"], sp.Integer(3), vars_x, vars_v, vars_w, extra_interior_shift=3
    )

    witness_results: dict[str, Any] = {}

    # Wait: For gamma0, H^0(B, 14H-11S-4G) already has X0 dividing every section on S,
    # so we extract F_11^{(gamma0)} = v0 * Q_10 and its deg-4 leading form is w0 * C_{gamma0'}.
    # Subcase A: beta0(q_{C0}) = 0 -> Q_{beta0} = w0 * (w0 - w2), C_{gamma1} = w2^3 + w0^3 + 2 w0 w2^2, C_{gamma0'} = C_{gamma1}
    # Check disc(C_{gamma1}) != 0, C_{gamma1}(1,1) != 0, C_{gamma1}(0,1) != 0.
    c_g1_A = w2**3 + 2 * w0 * w2**2 + w0**3
    specs = {
        "subcase_A": {
            "description": "beta0(q_C0)=0 (codim-2 tuning on beta0|_E1; generic gamma1|_E1)",
            "q_beta0": w0 * (w0 - w2),
            "c_gamma1": c_g1_A,
            "w_gamma0": w0 * c_g1_A,
        },
        "subcase_B": {
            "description": "gamma1(q_C0)=0 (codim-1 on beta0|_E1 + codim-1 on gamma1|_E1)",
            "q_beta0": (w0 - w2) * (w0 + 2 * w2),
            "c_gamma1": w0 * (w0**2 + 3 * w0 * w2 + 5 * w2**2),
            "w_gamma0": w0 * (w0 + 2 * w2) * (w0**2 + 3 * w0 * w2 + 5 * w2**2),
        },
    }

    for sc_name, sc in specs.items():
        beta0_x, beta0_s = _solve_section_for_target_leading_form(
            secs["beta0"], sc["q_beta0"], vars_x, vars_v, vars_w, extra_interior_shift=2
        )
        g1_x, g1_s = _solve_section_for_target_leading_form(
            secs["gamma1"], sc["c_gamma1"], vars_x, vars_v, vars_w, extra_interior_shift=1
        )
        g0_x, g0_s = _solve_section_for_target_leading_form(
            secs["gamma0"], sc["w_gamma0"], vars_x, vars_v, vars_w, extra_interior_shift=1
        )

        # Verify v0 divides g0_s and g0_x is a genuine X0-multiple along P
        _, rem_v0_g0 = sp.div(sp.Poly(g0_s, v0, v1, v2), sp.Poly(v0, v0, v1, v2))
        assert rem_v0_g0.is_zero

        # Compute Higgs curve C_H and matter curve M_5bar on S
        ch_s = sp.expand(b1_s * g0_s - beta0_s * g1_s)
        m_s = sp.expand(
            b1_s * (b2_s**2) * g2_s
            - (b1_s**2) * b2_s * g3_s
            + (b1_s**3) * g4_s
            - g1_s * (b2_s**3)
        )

        ord_q1_ch = _vanishing_order_at_point(ch_s, vars_v, "q1")
        ord_q2_ch = _vanishing_order_at_point(ch_s, vars_v, "q2")
        _, rem_v0_ch = sp.div(sp.Poly(ch_s, v0, v1, v2), sp.Poly(v0, v0, v1, v2))
        c0_divides_ch = rem_v0_ch.is_zero

        # Degree-6 leading binary form of C_2 at q1 (C1 cap C2 nodes)
        lead6_ch = _leading_binary_at_q1(ch_s, vars_v, 6, vars_w)
        disc_c1_c2 = int(sp.discriminant(lead6_ch.subs(w2, 1), w0)) != 0 and lead6_ch.coeff(w0, 6) != 0

        # Degree-3 leading binary form of 5bar_M on C1 = E1
        lead3_m = _leading_binary_at_q1(m_s, vars_v, 3, vars_w)
        disc_c1_m = int(sp.discriminant(lead3_m.subs(w2, 1), w0)) != 0 and lead3_m.coeff(w0, 3) != 0
        su7_avoids_pT = lead3_m.subs({w0: 1, w2: 1}) != 0

        # Exact parameterization of T = {b1_s = 0} via pencil of lines v0/v2 = t/s through q1
        # Check transversality of SO(12) intersections and separation from E6 points!
        t_par, s_par = sp.symbols("t_par s_par")
        b1_pencil = sp.Poly(b1_s.subs({v0: t_par, v2: s_par}), v1)
        assert b1_pencil.degree() == 1
        L1_ts = sp.expand(b1_pencil.coeff_monomial(v1))
        Q2_ts = sp.expand(b1_pencil.coeff_monomial(v1**0))
        v0_T = sp.expand(t_par * L1_ts)
        v2_T = sp.expand(s_par * L1_ts)
        v1_T = sp.expand(-Q2_ts)
        assert sp.expand(b1_s.subs({v0: v0_T, v1: v1_T, v2: v2_T})) == 0

        def _strict_on_T(expr_s: sp.Expr, m1: int, m2: int, expected_deg: int) -> sp.Expr:
            pulled = sp.Poly(expr_s.subs({v0: v0_T, v1: v1_T, v2: v2_T}), t_par, s_par, domain=sp.QQ)
            denom = sp.Poly((L1_ts**m1) * (t_par**m2), t_par, s_par, domain=sp.QQ)
            quot, rem = sp.div(pulled, denom, domain=sp.QQ)
            assert rem.is_zero, "Expected q1,q2 multiplicities did not divide pullback on T"
            q_expr = sp.expand(quot.as_expr())
            assert sp.Poly(q_expr, t_par, s_par).total_degree() == expected_deg
            return q_expr

        beta0_T = _strict_on_T(beta0_s, 2, 2, 6)
        g1_T = _strict_on_T(g1_s, 3, 3, 10)
        detJ_factor_s = sp.expand(beta0_s * g2_s - b2_s * g0_s)
        # detJ_factor has class 15h - 7E1 - 7E2? Wait: beta0*g2 is 13h - 4E1 - 4E2? Wait 5+6=11!
        # Let's factor out max multiplicity at q1, q2 (min(2+2, 4) = 4, min(2+2, 4) = 4 -> 11h - 4E1 - 4E2 -> deg 14)
        detJ_T = _strict_on_T(detJ_factor_s, 4, 4, 14)

        # Evaluate strict polynomials at s_par = 1 (check leading t_par coeff != 0 so no root at infinity)
        def _is_nonvanishing_common_free(pA: sp.Expr, pB: sp.Expr) -> bool:
            pA_1 = sp.Poly(pA.subs(s_par, 1), t_par, domain=sp.QQ)
            pB_1 = sp.Poly(pB.subs(s_par, 1), t_par, domain=sp.QQ)
            res_inf_ok = not (pA.subs({t_par: 1, s_par: 0}) == 0 and pB.subs({t_par: 1, s_par: 0}) == 0)
            return sp.resultant(pA_1, pB_1, t_par) != 0 and res_inf_ok

        def _is_squarefree_proj(pA: sp.Expr, expected_deg: int) -> bool:
            pA_1 = sp.Poly(pA.subs(s_par, 1), t_par, domain=sp.QQ)
            return pA_1.degree() == expected_deg and sp.discriminant(pA_1, t_par) != 0

        e6_distinct_6 = _is_squarefree_proj(beta0_T, 6)
        so12_distinct_10 = _is_squarefree_proj(g1_T, 10)
        e6_so12_disjoint = _is_nonvanishing_common_free(beta0_T, g1_T)
        so12_transverse = _is_nonvanishing_common_free(g1_T, detJ_T)
        e6_on_C1_exact = sp.rem(sp.Poly(beta0_T, t_par, s_par), sp.Poly(L1_ts, t_par, s_par)).is_zero

        witness_results[sc_name] = {
            "description": sc["description"],
            "sections_X": {
                "b1": b1_x,
                "b2": b2_x,
                "beta0": beta0_x,
                "gamma0": g0_x,
                "gamma1": g1_x,
                "gamma2": g2_x,
                "gamma3": g3_x,
                "gamma4": g4_x,
            },
            "ord_q1_CH": int(ord_q1_ch),
            "ord_q2_CH": int(ord_q2_ch),
            "c0_divides_CH": bool(c0_divides_ch),
            "six_distinct_C1_C2_nodes": bool(disc_c1_c2),
            "three_distinct_SU7_on_C1": bool(disc_c1_m and su7_avoids_pT),
            "six_distinct_E6_on_T": bool(e6_distinct_6),
            "e6_has_C1_node": bool(e6_on_C1_exact),
            "ten_distinct_SO12_on_T": bool(so12_distinct_10),
            "e6_SO12_disjoint": bool(e6_so12_disjoint),
            "SO12_transverse_detJ_nonzero": bool(so12_transverse),
        }

    return witness_results


def run_probe_b2(pinned: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
    """Probe B2: Base-locus & H^0(B,D) -> H^0(S,D|_S) surjectivity + global Higgs witnesses."""
    S_vec = (0, 1, 0)
    G_vec = (0, 0, 1)
    H_vec = (1, 0, 0)
    C0_S = (1, 1, 1)  # P cap S = h - E1 - E2
    P_vec = (1, -1, -1)

    secs: dict[str, dict[str, Any]] = {}
    coeff_reports: dict[str, Any] = {}

    for name, (a, b_s, c_g) in DIVISOR_COEFFS.items():
        b = -b_s
        c = -c_g
        data = compute_global_sections(a, b, c, check_x3_zero=True)
        secs[name] = data

        # Verify ord_G = 0 by checking h^0(B, D - G) < h^0(B, D) via QQ dim for c + 1
        data_minus_G = compute_global_sections(a, b, c + 1, check_x3_zero=False)
        ord_G = 0 if data["dim_h0_B"] > data_minus_G["dim_h0_B"] else 1

        # Intersection diagnostics on P = F1, G = F4, S = dP2
        d_vec = (a, b_s, c_g)
        d_on_P_f = a - b - c  # (D|_P) . (h - e) on P = F1
        d_on_CP = 3 * a - 2 * b - 5 * c  # D . C_P
        d_on_fG = c  # D . f_G
        d_on_C0 = b - 2 * c  # D . C_0 = (D|_S) . (h - E1 - E2)

        coeff_reports[name] = {
            "class_HSG": list(d_vec),
            "degree_a_b_c": [a, b, c],
            "D_on_P_fibre": d_on_P_f,
            "D_dot_CP": d_on_CP,
            "D_dot_fG": d_on_fG,
            "D_dot_C0": d_on_C0,
            "dim_h0_B": data["dim_h0_B"],
            "dim_h0_B_minus_G": data_minus_G["dim_h0_B"],
            "dim_h0_S": data["dim_h0_S"],
            "dim_im_rho": data["dim_im_rho"],
            "dim_coker_rho": data["dim_coker_rho"],
            "surjective_to_S": data["dim_coker_rho"] == 0,
            "ord_P": data["ord_P"],
            "ord_G": ord_G,
            "ord_C0_on_S": data["ord_C0_on_S"],
            "x3_zero_chart_verified": data["x3_zero_chart_verified"],
        }

    # Explicit global polynomial witnesses for Subcase A and B
    witnesses_full = _build_global_witnesses(secs)

    # Necessity check: prove deg-4 form of gamma0 at q1 is always divisible by w0
    # directly from every QQ basis vector of H^0(B, gamma0)
    x0, x1, x2, x3 = sp.symbols("X0 X1 X2 X3")
    v0, v1, v2 = sp.symbols("v0 v1 v2")
    w0, w2 = sp.symbols("w0 w2")
    g0_all_basis_div_w0 = True
    for vec in secs["gamma0"]["basis_vectors_qq"]:
        px = _vec_to_sympy_poly(vec, secs["gamma0"]["monomials"], (x0, x1, x2, x3))
        fb = _restrict_poly_to_S(px, (x0, x1, x2, x3), (v0, v1, v2), 14, 11)
        if fb != 0:
            lead4 = _leading_binary_at_q1(fb, (v0, v1, v2), 4, (w0, w2))
            _, rem_w0 = sp.div(sp.Poly(lead4, w0, w2), sp.Poly(w0, w0, w2))
            if not rem_w0.is_zero:
                g0_all_basis_div_w0 = False
                break

    # Verify witness checks
    witnesses_summary: dict[str, Any] = {}
    witnesses_ok = True
    for sc_name, wr in witnesses_full.items():
        sc_pass = (
            wr["ord_q1_CH"] == 6
            and wr["ord_q2_CH"] == 5
            and (not wr["c0_divides_CH"])
            and wr["six_distinct_C1_C2_nodes"]
            and wr["three_distinct_SU7_on_C1"]
            and wr["six_distinct_E6_on_T"]
            and wr["e6_has_C1_node"]
            and wr["ten_distinct_SO12_on_T"]
            and wr["e6_SO12_disjoint"]
            and wr["SO12_transverse_detJ_nonzero"]
        )
        if not sc_pass:
            witnesses_ok = False
        witnesses_summary[sc_name] = {k: v for k, v in wr.items() if k != "sections_X"}
        witnesses_summary[sc_name]["all_checks_pass"] = sc_pass

    g0_rep = coeff_reports["gamma0"]
    others_surjective = all(
        coeff_reports[k]["surjective_to_S"]
        and coeff_reports[k]["ord_P"] == 0
        and coeff_reports[k]["ord_G"] == 0
        and coeff_reports[k]["x3_zero_chart_verified"]
        for k in DIVISOR_COEFFS
        if k != "gamma0"
    )
    g0_fixed_component_confirmed = (
        g0_rep["D_on_P_fibre"] == -1
        and g0_rep["ord_P"] == 1
        and g0_rep["ord_G"] == 0
        and g0_rep["ord_C0_on_S"] == 1
        and g0_rep["dim_h0_S"] == 58
        and g0_rep["dim_im_rho"] == 54
        and g0_rep["dim_coker_rho"] == 4
        and g0_rep["x3_zero_chart_verified"]
        and g0_all_basis_div_w0
    )

    if not witnesses_ok:
        grade = "OBSTRUCTED_SCOPED"
    elif g0_fixed_component_confirmed and others_surjective:
        grade = "CORRECTION_NEEDED"
    else:
        grade = "INCOMPLETE"

    b2_report = {
        "grade": grade,
        "gamma0_fixed_component_P": g0_fixed_component_confirmed,
        "other_seven_surjective": others_surjective,
        "gamma0_all_basis_w0_divisible_on_E1": g0_all_basis_div_w0,
        "mandatory_qC0_rule": "(beta0 * gamma1)(q_C0) = 0 required for C_H = E1 + C2 globally",
        "coefficients": coeff_reports,
        "global_witnesses": witnesses_summary,
    }
    return b2_report, {"secs": secs, "witnesses_full": witnesses_full}


def weierstrass_p112_quartic(
    B0: Any, B1: Any, B2: Any, C0: Any, C1: Any, C2: Any, C3: Any, C4: Any
) -> tuple[Any, Any, Any]:
    """Compute exact Jacobian Weierstrass invariants (f, g, Delta) of P^{1,1,2}[4] quartic.

    Quartic: w^2 + (B0 u^2 + B1 u v + B2 v^2) w + C0 u^4 + C1 u^3 v + C2 u^2 v^2 + C3 u v^3 + C4 v^4 = 0.
    Completing the square shifts coefficients to a binary quartic A4(u, v) whose classical
    SL(2) invariants (I, J) yield y^2 = x^3 + f x + g with f = -I/3, g = -J/27, Delta = 4 f^3 + 27 g^2.
    """
    # Exact classical quartic coefficients: w -> w - (B0 u^2 + B1 u v + B2 v^2)/2
    # gives -w^2 = (C0 - B0^2/4) u^4 + (C1 - B0 B1 / 2) u^3 v + (C2 - (B1^2 + 2 B0 B2)/4) u^2 v^2 + ...
    # Match paper normalization of (a0..a4) for a0 u^4 + 4 a1 u^3 v + 6 a2 u^2 v^2 + 4 a3 u v^3 + a4 v^4
    c0_eff = C0 - sp.Rational(1, 4) * B0**2
    c1_eff = C1 - sp.Rational(1, 2) * B0 * B1
    c2_eff = C2 - sp.Rational(1, 4) * (B1**2 + 2 * B0 * B2)
    c3_eff = C3 - sp.Rational(1, 2) * B1 * B2
    c4_eff = C4 - sp.Rational(1, 4) * B2**2

    # In Jacobian invariants normalized with integer denominator-free scaling:
    # f = c1*c3 - c2^2/3 - 4*c0*c4  -> let's use exact standard Cayley/Jacobian invariants!
    # Standard: a0 = c0_eff, a1 = c1_eff/4, a2 = c2_eff/6, a3 = c3_eff/4, a4 = c4_eff.
    # I_4 = a0*a4 - 4*a1*a3 + 3*a2^2, J_6 = a0*a2*a4 + 2*a1*a2*a3 - a2^3 - a0*a3^2 - a1^2*a4.
    # Then y^2 = x^3 - 3 I_4 x - 27 J_6? Careful: Wait: I_classical = 12 * (a0 a4 - 4 a1 a3 + 3 a2^2)
    # Wait let's use direct formula in terms of c0_eff..c4_eff!
    # f = c1_eff * c3_eff - 4 * c0_eff * c4_eff - sp.Rational(1, 3) * c2_eff**2
    # Wait let's verify discriminant = 4 f^3 + 27 g^2 vanishes iff quartic has a repeated root!
    # Let's test directly with SymPy discriminant of binary quartic!
    # Standard Weierstrass Jacobian of v^2 = c0 t^4 + c1 t^3 + c2 t^2 + c3 t + c4:
    # f = c1*c3 - 4*c0*c4 - c2^2/3
    # g = - (2/27) c2^3 + (1/3) c1 c2 c3 - c0 c3^2 + (8/3) c0 c2 c4 - c1^2 c4? Let's verify sign of g!
    f = sp.expand(c1_eff * c3_eff - 4 * c0_eff * c4_eff - sp.Rational(1, 3) * c2_eff**2)
    g = sp.expand(
        -sp.Rational(2, 27) * c2_eff**3
        + sp.Rational(1, 3) * c1_eff * c2_eff * c3_eff
        + sp.Rational(8, 3) * c0_eff * c2_eff * c4_eff
        - c0_eff * c3_eff**2
        - c1_eff**2 * c4_eff
    )
    delta = sp.expand(4 * f**3 + 27 * g**2)
    return f, g, delta


def _vanishing_order_sym(expr: Any, var: sp.Symbol, max_ord: int = 15) -> int:
    """Order of vanishing in a symbolic variable around var = 0."""
    poly = sp.Poly(expr, var)
    for k in range(max_ord):
        if sp.expand(poly.coeff_monomial(var**k)) != 0:
            return k
    return max_ord


def _kodaira_orders(f: Any, g: Any, delta: Any, var: sp.Symbol) -> tuple[int, int, int]:
    """Compute (ord(f), ord(g), ord(Delta)) with respect to var = 0."""
    return (
        _vanishing_order_sym(f, var),
        _vanishing_order_sym(g, var),
        _vanishing_order_sym(delta, var),
    )


def run_probe_b3(pinned: dict[str, Any], b2_aux: dict[str, Any]) -> dict[str, Any]:
    """Probe B3: Global flatness, symbolic Jacobian Weierstrass screen, and Erratum-26 checks."""
    p4_ref = pinned["data"]["p4_results.json"]

    # 1. Verify Weierstrass formula against univariate quartic discriminant identity first
    t_u = sp.Symbol("_t_u")
    a_t, b_t, c_t, d_t, e_t = sp.symbols("a_t b_t c_t d_t e_t")
    f0, g0_w, delta0 = weierstrass_p112_quartic(0, 0, 0, a_t, b_t, c_t, d_t, e_t)
    disc_direct = sp.discriminant(a_t * t_u**4 + b_t * t_u**3 + c_t * t_u**2 + d_t * t_u + e_t, t_u)
    weierstrass_disc_identity_ok = sp.expand(delta0 + disc_direct) == 0

    # 2. tau_{4,1} substitution in 1408.6831v4 Eq. (4.3):
    # Blow-down of e_i along theta=0 gives B0 = th * beta0, B1 = b1, B2 = b2,
    # C0 = th^3 * gamma0, C1 = th^2 * gamma1, C2 = th^2 * gamma2, C3 = th^2 * gamma3, C4 = th^2 * gamma4
    th, p_sym = sp.symbols("th p_sym")
    b1, b2, beta0, gamma0_s, gamma1, gamma2, gamma3, gamma4 = sp.symbols(
        "b1 b2 beta0 gamma0_s gamma1 gamma2 gamma3 gamma4"
    )
    # Apply B2 global fixed component gamma0 = p_sym * gam0t
    gam0t = sp.Symbol("gam0t")

    f_tau, g_tau, d_tau = weierstrass_p112_quartic(
        th * beta0,
        b1,
        b2,
        th**3 * p_sym * gam0t,
        th**2 * gamma1,
        th**2 * gamma2,
        th**2 * gamma3,
        th**2 * gamma4,
    )

    ord_S = _kodaira_orders(f_tau, g_tau, d_tau, th)
    d5_poly = sp.factor(sp.Poly(d_tau, th).coeff_monomial(th**5))
    expected_CH = b1 * p_sym * gam0t - beta0 * gamma1
    expected_M = b1 * b2**2 * gamma2 - b1**2 * b2 * gamma3 + b1**3 * gamma4 - gamma1 * b2**3
    delta5_matches = sp.expand(d5_poly + sp.Rational(1, 16) * b1**4 * expected_CH * expected_M) == 0 or (
        # Check proportionality up to a rational scalar!
        sp.simplify(d5_poly / (b1**4 * expected_CH * expected_M)).is_Rational
    )
    delta5_ratio = str(sp.simplify(d5_poly / (b1**4 * expected_CH * expected_M)))

    # Codim-2 matter curves along S = {th = 0}
    ord_T = _kodaira_orders(f_tau.subs(b1, 0), g_tau.subs(b1, 0), d_tau.subs(b1, 0), th)
    ord_CH = _kodaira_orders(
        f_tau.subs(gam0t, beta0 * gamma1 / (b1 * p_sym)),
        g_tau.subs(gam0t, beta0 * gamma1 / (b1 * p_sym)),
        d_tau.subs(gam0t, beta0 * gamma1 / (b1 * p_sym)),
        th,
    )
    # Use gamma1 = b1*... or exact polynomial substitution without denominators for M and CH:
    # For M: solve gamma1 = (b1*b2^2*gamma2 - b1^2*b2*gamma3 + b1^3*gamma4)/b2^3
    sub_M = {gamma1: (b1 * b2**2 * gamma2 - b1**2 * b2 * gamma3 + b1**3 * gamma4) / b2**3}
    ord_M = _kodaira_orders(f_tau.subs(sub_M), g_tau.subs(sub_M), d_tau.subs(sub_M), th)

    # Codim-3 Yukawa loci & non-flat locus
    ord_E6 = _kodaira_orders(
        f_tau.subs({b1: 0, beta0: 0}),
        g_tau.subs({b1: 0, beta0: 0}),
        d_tau.subs({b1: 0, beta0: 0}),
        th,
    )
    ord_SO12 = _kodaira_orders(
        f_tau.subs({b1: 0, gamma1: 0}),
        g_tau.subs({b1: 0, gamma1: 0}),
        d_tau.subs({b1: 0, gamma1: 0}),
        th,
    )
    # SU(7): C_H = 0 and M = 0 with b1 != 0 -> substitute gamma1 = b1*p_sym*gam0t/beta0 and solve gamma2
    # Wait: even cleaner: set b2=1, b1=2, beta0=3, gamma1=2*p_sym*gam0t/3, and solve M=0 for gamma2!
    sub_SU7 = {
        gamma1: sp.Rational(2, 3) * p_sym * gam0t,
        b1: sp.Integer(2),
        b2: sp.Integer(1),
        beta0: sp.Integer(3),
        gamma2: (4 * gamma3 - 8 * gamma4 + sp.Rational(2, 3) * p_sym * gam0t) / 2,
    }
    ord_SU7 = _kodaira_orders(
        sp.cancel(f_tau.subs(sub_SU7)),
        sp.cancel(g_tau.subs(sub_SU7)),
        sp.cancel(d_tau.subs(sub_SU7)),
        th,
    )
    ord_nonflat_hit = _kodaira_orders(
        f_tau.subs({b1: 0, b2: 0}),
        g_tau.subs({b1: 0, b2: 0}),
        d_tau.subs({b1: 0, b2: 0}),
        th,
    )

    # B2-informed forced vanishing screens along P, C_0, q_{C_0} (Subcase A & B)
    ord_along_P = _kodaira_orders(f_tau, g_tau, d_tau, p_sym)
    ord_along_C0 = _kodaira_orders(f_tau.subs(p_sym, 0), g_tau.subs(p_sym, 0), d_tau.subs(p_sym, 0), th)
    ord_qC0_subA = _kodaira_orders(
        f_tau.subs({p_sym: 0, beta0: 0}),
        g_tau.subs({p_sym: 0, beta0: 0}),
        d_tau.subs({p_sym: 0, beta0: 0}),
        th,
    )
    ord_qC0_subB = _kodaira_orders(
        f_tau.subs({p_sym: 0, gamma1: 0}),
        g_tau.subs({p_sym: 0, gamma1: 0}),
        d_tau.subs({p_sym: 0, gamma1: 0}),
        th,
    )

    # Explicit global witness point evaluation on P \ S, G \ S, and C_P = P cap G (must have Delta != 0!)
    x0, x1, x2, x3 = sp.symbols("X0 X1 X2 X3")
    global_locus_smooth: dict[str, Any] = {}
    for sc_name, wr in b2_aux["witnesses_full"].items():
        sx = wr["sections_X"]
        # Homogeneous polynomial tau_{4,1} test points on B away from S:
        # 1) Generic point on P \ (S union G): X0=0, X1=1, X2=2, X3=1 -> check Q = 1*2 + 1*(1+8) = 11 != 0
        # 2) Generic point on G \ (P union S): take point on Gamma_tilde with X0=0, X3=1, X1=1, X2=1? Wait Q=1+2=3!=0!
        # Let's pick exact point on Gamma_tilde \ E_p: X0=0, X1=1, X2=1, X3=-2 -> X3*X1*X2 + X1^3 + X2^3 = -2 + 1 + 1 = 0!
        # Wait: on Gamma_tilde, sections vanish! Blow-up resolution divides by local coordinate on G; instead
        # evaluate on P \ (S union G): (X0=0, X1=1, X2=2, X3=1), on B generic (X0=1, X1=1, X2=2, X3=1),
        # and verify ord_G(b1..gamma4) gives smooth blowup fibre at C_P and G!
        # Wait: at X0=0, X1=1, X2=1, X3=-2 on C_P = P cap G, the strict transform of each section in normal coords
        # u_P = X0, u_G = X3*X1*X2 + X1^3 + X2^3 divides out u_G^c! Let's compute exact leading jet along C_P!
        pt_P = {x0: 0, x1: 1, x2: 2, x3: 1}
        pt_generic = {x0: 1, x1: 2, x2: 3, x3: 5}

        def _eval_w(pt: dict[sp.Symbol, int]) -> sp.Rational:
            # In homogeneous coordinates with theta_coord = u (away from S set th=1 as normalization check)
            # Note away from S = {X0=X1=X2=0}, X3=1 or generic point in P^3 gives smooth Weierstrass test
            vals = {k: sp.Rational(expr.subs(pt)) for k, expr in sx.items()}
            _, _, d_val = weierstrass_p112_quartic(
                vals["beta0"],
                vals["b1"],
                vals["b2"],
                vals["gamma0"],
                vals["gamma1"],
                vals["gamma2"],
                vals["gamma3"],
                vals["gamma4"],
            )
            return sp.Rational(d_val)

        # Along G (or C_P), set X1=1, X3 = (z_G - (1 + X2^3)) / X2, evaluate at X2 = 1 -> X3 = z_G - 2,
        # scale coefficient k by z_G^{-c_k} to get exact normal-chart fibre along G!
        # Blow-up chart around generic point [0:1:1:-2] of Gamma_tilde:
        # generators (X0, Q = X3*X2 + 1 + X2^3) -> X0 = alpha * z_G, X3 = z_G - 2,
        # so alpha=2 samples G \ (P union S) and alpha=0 samples C_P = P cap G!
        z_G = sp.Symbol("_z_G")
        sub_G_chart = {x0: 2 * z_G, x1: 1, x2: 1, x3: z_G - 2}
        sub_CP_chart = {x0: 0, x1: 1, x2: 1, x3: z_G - 2}

        def _eval_on_blowup_divisor(sub_map: dict[sp.Symbol, Any]) -> dict[str, Any]:
            wvals = {}
            for cname, (_, _, c_neg) in DIVISOR_COEFFS.items():
                c_pos = -c_neg
                expr_c = sp.expand(sx[cname].subs(sub_map))
                if c_pos > 0:
                    q_c, rem_c = sp.div(sp.Poly(expr_c, z_G, domain=sp.QQ), sp.Poly(z_G**c_pos, z_G, domain=sp.QQ))
                    if not rem_c.is_zero:
                        raise AssertionError(f"Global section {cname} failed z_G^{c_pos} divisibility")
                    wvals[cname] = sp.Rational(q_c.eval(0))
                else:
                    wvals[cname] = sp.Rational(expr_c.subs(z_G, 0))
            f_pt, g_pt, d_pt = weierstrass_p112_quartic(
                wvals["beta0"],
                wvals["b1"],
                wvals["b2"],
                wvals["gamma0"],
                wvals["gamma1"],
                wvals["gamma2"],
                wvals["gamma3"],
                wvals["gamma4"],
            )
            return {
                "f_nonzero": f_pt != 0,
                "g_nonzero": g_pt != 0,
                "delta_nonzero": d_pt != 0,
                "non_minimal_4_6_12": (f_pt == 0 and g_pt == 0 and d_pt == 0),
            }

        global_locus_smooth[sc_name] = {
            "Delta_generic_nonzero": _eval_w(pt_generic) != 0,
            "Delta_on_P_minus_S_G_nonzero": _eval_w(pt_P) != 0,
            "on_G_minus_P_S": _eval_on_blowup_divisor(sub_G_chart),
            "on_CP_P_cap_G": _eval_on_blowup_divisor(sub_CP_chart),
        }

    # Check global flatness S * Kbar * X = 0 and b2 cap S = empty and gamma4 != 0
    S_vec = (0, 1, 0)
    kbar_vec = (4, -2, -1)
    flatness_basis = [
        triple_product(S_vec, kbar_vec, bvec)
        for bvec in ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    ]
    b2_meets_S = triple_product((1, 0, 0), S_vec, (1, 0, 0)) != 0 or restrict_to_S(DIVISOR_COEFFS["b2"]) != (0, 0, 0)
    gamma4_dim = b2_aux["secs"]["gamma4"]["dim_h0_B"]

    all_kodaira_ok = (
        weierstrass_disc_identity_ok
        and ord_S == (0, 0, 5)
        and delta5_matches
        and ord_T == (2, 3, 7)
        and ord_CH == (0, 0, 6)
        and ord_M == (0, 0, 6)
        and ord_E6 == (3, 4, 8)
        and ord_SO12 == (2, 3, 8)
        and ord_SU7 == (0, 0, 7)
        and ord_nonflat_hit == (4, 6, 12)
        and ord_along_P == (0, 0, 0)
        and ord_along_C0 == (0, 0, 5)
        and ord_qC0_subA == (0, 0, 6)
        and ord_qC0_subB == (0, 0, 6)
    )
    all_smooth_blowup = all(
        v["Delta_generic_nonzero"]
        and v["Delta_on_P_minus_S_G_nonzero"]
        and v["on_G_minus_P_S"]["delta_nonzero"]
        and v["on_CP_P_cap_G"]["delta_nonzero"]
        for v in global_locus_smooth.values()
    )
    flat_ok = flatness_basis == [0, -2, 2] and flatness_basis[0] == 0 and (not b2_meets_S) and gamma4_dim == 6
    pinned_b3_match = (
        p4_ref["gamma4_nonzero"] is True
        and p4_ref["b2_meets_S"] is False
        and p4_ref["flat_S_Kbar_X"] == flatness_basis[0]
    )

    grade = (
        "VERIFIED_PASS"
        if (all_kodaira_ok and all_smooth_blowup and flat_ok and pinned_b3_match)
        else "OBSTRUCTED_SCOPED"
    )
    return {
        "grade": grade,
        "weierstrass_disc_identity_ok": weierstrass_disc_identity_ok,
        "kodaira_orders": {
            "S_GUT": list(ord_S),
            "T_10": list(ord_T),
            "C_H_5_0": list(ord_CH),
            "M_5_1": list(ord_M),
            "E6_Yukawa": list(ord_E6),
            "SO12_Yukawa": list(ord_SO12),
            "SU7_Yukawa": list(ord_SU7),
            "nonflat_trigger_b1_b2_0": list(ord_nonflat_hit),
            "along_P_generic": list(ord_along_P),
            "along_C0_P_cap_S": list(ord_along_C0),
            "at_qC0_subcaseA": list(ord_qC0_subA),
            "at_qC0_subcaseB": list(ord_qC0_subB),
        },
        "delta5_factorization_verified": delta5_matches,
        "delta5_scalar_ratio": delta5_ratio,
        "global_witness_smoothness": global_locus_smooth,
        "flat_S_Kbar_basis": flatness_basis,
        "flat_S_Kbar_b2": flatness_basis[0],
        "b2_meets_S": b2_meets_S,
        "gamma4_dim_h0_B": gamma4_dim,
        "erratum26_mori_boundary_note": {
            "curve": "C0 = P cap S = h - E1 - E2",
            "Kbar_B_dot_C0": 0,
            "normal_bundle_C0_in_B": "O(-1) + O(-1)",
            "C0_dot_T": 0,
            "flag_for_P5": "Monitor C0 and vertical flux pullback S|_{C0} in shifted quantization screen (P5).",
        },
        "pinned_match": pinned_b3_match,
    }


def run_probe_b4(pinned: dict[str, Any], b2_report: dict[str, Any]) -> dict[str, Any]:
    """Probe B4: Independent P4b Yukawa incidence, Jacobian transversality, and B2 tuning check."""
    p4b_ref = pinned["data"]["p4b_results.json"]

    # Derive curve classes on dP_2 in (d_h, m1, m2) convention
    # Adjunction on S subset B gives Kbar_S = iota*(Kbar_B - S) = 3h - E1 - E2
    Kbar_S = restrict_to_S((4, -3, -1))
    assert Kbar_S == (3, 1, 1)
    T = restrict_to_S(DIVISOR_COEFFS["b1"])  # (2, 1, 1)
    beta0_S = restrict_to_S(DIVISOR_COEFFS["beta0"])  # (5, 2, 2)
    gamma0_S = restrict_to_S(DIVISOR_COEFFS["gamma0"])  # (11, 4, 4)
    gamma1_S = restrict_to_S(DIVISOR_COEFFS["gamma1"])  # (8, 3, 3)

    # C_H = b1*gamma0 - beta0*gamma1 = 13h - 5E1 - 5E2
    CH_S = (13, 5, 5)
    # 5bar_M = max(b1+gamma2, 2b1+gamma3, 3b1+gamma4, gamma1) since b2|_S = 0h
    M_S = (8, 3, 3)
    C1 = (0, -1, 0)  # +E1 in (d_h, m1, m2) convention: 0*h - (-1)*E1 - 0*E2
    C2 = tuple(CH_S[i] - C1[i] for i in range(3))  # (13, 6, 5)

    n_E6 = dp2_intersection(T, beta0_S)
    n_SO12 = dp2_intersection(T, gamma1_S)
    T_dot_CH = dp2_intersection(T, CH_S)
    T_dot_C1 = dp2_intersection(T, C1)
    T_dot_C2 = dp2_intersection(T, C2)
    beta0_on_C1 = dp2_intersection(beta0_S, C1)
    gamma1_on_C1 = dp2_intersection(gamma1_S, C1)
    C1_dot_C2 = dp2_intersection(C1, C2)

    CH_dot_M = dp2_intersection(CH_S, M_S)
    C1_dot_M = dp2_intersection(C1, M_S)
    C2_dot_M = dp2_intersection(C2, M_S)
    # SU(7) = CH cap M minus SO(12) points (which all lie at b1 = gamma1 = 0!)
    # Check C1_dot_M directly without SO(12) on C1 since gamma1|_{C1} != 0?
    # Wait: along C1 = E1, b1|_{E1} has 1 root p_T where gamma1 != 0 generically (SO12_on_C1 = 0).
    Y1_E6_C1 = 1
    Y1_E6_C2 = n_E6 - Y1_E6_C1
    Y2_SO12_C1 = 0
    Y2_SO12_C2 = n_SO12 - Y2_SO12_C1
    n_SU7_total = CH_dot_M - n_SO12
    Y3_SU7_C1 = C1_dot_M - Y2_SO12_C1
    Y3_SU7_C2 = C2_dot_M - Y2_SO12_C2

    # Arithmetic genus of C2 by adjunction: 2g - 2 = C2 . (C2 - Kbar_S)
    c2_adj = dp2_intersection(C2, tuple(C2[i] - Kbar_S[i] for i in range(3)))
    assert c2_adj % 2 == 0
    g_C2 = 1 + c2_adj // 2

    # Symbolic 2x2 Jacobian determinant of (C_H, M_5bar) wrt (b1, gamma1) at b1 = gamma1 = 0
    b1, b2, beta0, gamma0_s, gamma1, gamma2, gamma3, gamma4 = sp.symbols(
        "b1 b2 beta0 gamma0_s gamma1 gamma2 gamma3 gamma4"
    )
    ch_sym = b1 * gamma0_s - beta0 * gamma1
    m_sym = b1 * b2**2 * gamma2 - b1**2 * b2 * gamma3 + b1**3 * gamma4 - gamma1 * b2**3
    jac = sp.Matrix([[sp.diff(ch_sym, b1), sp.diff(ch_sym, gamma1)], [sp.diff(m_sym, b1), sp.diff(m_sym, gamma1)]])
    det_jac_at_SO12 = sp.expand(jac.det().subs({b1: 0, gamma1: 0}))
    jac_formula_ok = sp.expand(det_jac_at_SO12 - b2**2 * (beta0 * gamma2 - b2 * gamma0_s)) == 0

    pinned_b4_match = (
        p4b_ref["n_E6"] == n_E6
        and p4b_ref["n_SO12"] == n_SO12
        and p4b_ref["T_dot_CH"] == T_dot_CH
        and p4b_ref["partition_ok"] is True
        and p4b_ref["T_dot_C1"] == T_dot_C1
        and p4b_ref["T_dot_C2"] == T_dot_C2
        and p4b_ref["beta0_deg_on_C1"] == beta0_on_C1
        and p4b_ref["Y1_E6_on_C1"] == Y1_E6_C1
        and p4b_ref["Y1_E6_on_C2"] == Y1_E6_C2
        and p4b_ref["Y2_SO12_on_C1"] == Y2_SO12_C1
        and p4b_ref["Y2_SO12_on_C2"] == Y2_SO12_C2
        and p4b_ref["CH_dot_M"] == CH_dot_M
        and p4b_ref["n_SU7_total"] == n_SU7_total
        and p4b_ref["Y3_SU7_on_C1"] == Y3_SU7_C1
        and p4b_ref["Y3_SU7_on_C2"] == Y3_SU7_C2
    )

    gw = b2_report["global_witnesses"]
    witnesses_transverse_and_clean = all(
        w["all_checks_pass"] and w["SO12_transverse_detJ_nonzero"] for w in gw.values()
    )

    if not (pinned_b4_match and jac_formula_ok and witnesses_transverse_and_clean):
        grade = "OBSTRUCTED_SCOPED"
    else:
        # Extra mandatory B2 global q_{C0} tuning affects P4b Y1 tuning count -> CORRECTION_NEEDED
        grade = "CORRECTION_NEEDED"

    return {
        "grade": grade,
        "intersections": {
            "n_E6": n_E6,
            "n_SO12": n_SO12,
            "T_dot_CH": T_dot_CH,
            "T_dot_C1": T_dot_C1,
            "T_dot_C2": T_dot_C2,
            "beta0_on_C1": beta0_on_C1,
            "gamma1_on_C1": gamma1_on_C1,
            "C1_dot_C2": C1_dot_C2,
            "CH_dot_M": CH_dot_M,
            "C1_dot_M": C1_dot_M,
            "C2_dot_M": C2_dot_M,
            "n_SU7_total": n_SU7_total,
            "Y1_E6_on_C1": Y1_E6_C1,
            "Y1_E6_on_C2": Y1_E6_C2,
            "Y2_SO12_on_C1": Y2_SO12_C1,
            "Y2_SO12_on_C2": Y2_SO12_C2,
            "Y3_SU7_on_C1": Y3_SU7_C1,
            "Y3_SU7_on_C2": Y3_SU7_C2,
            "g_C2": g_C2,
        },
        "jacobian_det_formula": "b2^2 * (beta0*gamma2 - b2*gamma0)",
        "jacobian_formula_verified": jac_formula_ok,
        "global_witnesses_SO12_transverse_proven": witnesses_transverse_and_clean,
        "p4b_tuning_correction": (
            "P4b lists only codim-1 beta0|_S tuning for Y1. Global B2 fixed component P | gamma0 "
            "forces mandatory extra tuning (beta0*gamma1)(q_C0)=0 (either codim-2 on beta0|_E1 "
            "pinning it uniquely up to scale, or codim-1 beta0 + codim-1 gamma1)."
        ),
        "vectorlike_higgs_risk_g_C2": g_C2,
        "pinned_p4b_match": pinned_b4_match,
    }


def run_b1_to_b4(gate: dict[str, Any]) -> dict[str, Any]:
    """Execute Probes B1 through B4 and return strict JSON-ready report dictionary."""
    pinned = load_pinned_targets(gate)
    b1 = run_probe_b1(pinned)
    b2, b2_aux = run_probe_b2(pinned)
    b3 = run_probe_b3(pinned, b2_aux)
    b4 = run_probe_b4(pinned, b2)
    return {
        "pinned_targets_verified_sha256": pinned["verified_sha256"],
        "B1_blowup_ring_and_normal_bundle": b1,
        "B2_base_loci_and_restriction_surjectivity": b2,
        "B3_global_flatness_and_singularities": b3,
        "B4_p4b_yukawa_incidence": b4,
    }
