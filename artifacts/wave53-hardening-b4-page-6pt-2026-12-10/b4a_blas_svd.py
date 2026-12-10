"""Pillar B4a: 60-dps canonical Jacobi reference + canonical SVD/projector BLAS unification."""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import mpmath as mp
import numpy as np
from scipy import linalg, sparse


def _ensure_cavity(inputs_root: Path):
    cav_dir = str(inputs_root / "exploratory/wave51_audit_x_horizon_page_5pt_r3")
    if cav_dir not in sys.path:
        sys.path.insert(0, cav_dir)
    import cavity
    return cavity


def tridiag_jacobi_eigh_mp(ctx, blk):
    """Exact high-precision Hermitian tridiagonal eigensolver via real-symmetric conjugation + Jacobi."""
    n = blk.rows
    if n == 1:
        return [ctx.re(blk[0, 0])], ctx.eye(1)
    phases = [ctx.mpc(0, 1) ** k for k in range(n)]
    mat = ctx.zeros(n)
    for i in range(n):
        mat[i, i] = ctx.re(blk[i, i])
        if i + 1 < n:
            val = ctx.re(phases[i].conjugate() * blk[i, i + 1] * phases[i + 1])
            mat[i, i + 1] = mat[i + 1, i] = val

    vec = ctx.eye(n)
    eps = ctx.mpf(10) ** (-(ctx.dps - 4))
    for _ in range(50):
        max_off = ctx.zero
        for p in range(n - 1):
            for q in range(p + 1, n):
                apq = mat[p, q]
                if abs(apq) > max_off:
                    max_off = abs(apq)
                if abs(apq) <= eps:
                    continue
                tau = (mat[q, q] - mat[p, p]) / (2 * apq)
                t = (ctx.one if tau >= 0 else -ctx.one) / (abs(tau) + ctx.sqrt(1 + tau * tau))
                c = ctx.one / ctx.sqrt(1 + t * t)
                s = t * c
                app, aqq = mat[p, p], mat[q, q]
                mat[p, p] = app - t * apq
                mat[q, q] = aqq + t * apq
                mat[p, q] = mat[q, p] = ctx.zero
                for r in range(n):
                    if r != p and r != q:
                        arp, arq = mat[r, p], mat[r, q]
                        mat[r, p] = mat[p, r] = c * arp - s * arq
                        mat[r, q] = mat[q, r] = s * arp + c * arq
                for r in range(n):
                    vrp, vrq = vec[r, p], vec[r, q]
                    vec[r, p] = c * vrp - s * vrq
                    vec[r, q] = s * vrp + c * vrq
        if max_off <= eps:
            break

    order = sorted(range(n), key=lambda i: mat[i, i])
    vals = [mat[i, i] for i in order]
    unitary = ctx.zeros(n)
    for col, orig in enumerate(order):
        for r in range(n):
            unitary[r, col] = phases[r] * vec[r, orig]
        # Canonical phase-pivot gauge fix: largest-magnitude component real positive
        piv_idx = max(range(n), key=lambda r: abs(unitary[r, col]))
        piv = unitary[piv_idx, col]
        phase_fix = piv.conjugate() / abs(piv)
        for r in range(n):
            unitary[r, col] *= phase_fix
    return vals, unitary


def _sparse_nz(mat) -> dict[tuple[int, int], object]:
    n = mat.rows
    nz = {}
    for r in range(n):
        for c in range(n):
            val = mat[r, c]
            if val != 0:
                nz[(r, c)] = val
    return nz


def _sp_mul_left(a_nz, b_rows):
    out = {}
    for (r, k), av in a_nz.items():
        if k in b_rows:
            for c, bv in b_rows[k]:
                out[(r, c)] = out.get((r, c), 0) + av * bv
    return out


def _sp_mul_right(a_rows, b_nz):
    a_cols = {}
    for r, items in a_rows.items():
        for k, av in items:
            a_cols.setdefault(k, []).append((r, av))
    out = {}
    for (k, c), bv in b_nz.items():
        if k in a_cols:
            for r, av in a_cols[k]:
                out[(r, c)] = out.get((r, c), 0) + av * bv
    return out


def _sp_to_np(entries, n: int) -> np.ndarray:
    arr = np.zeros((n, n), dtype=np.complex128)
    for (r, c), val in entries.items():
        arr[r, c] = complex(val)
    return arr


def _dressing_m1_f64(w: np.ndarray, m_val: float, x: float, spin: complex) -> np.ndarray:
    """High-accuracy dressing - 1 avoiding catastrophic cancellation near 1 for small x."""
    a = (m_val + 1j * w) / 2.0

    def log_phi(y):
        z = x * y
        z2 = z * z
        x2 = x * x
        l1 = z2 / 6.0 - (z2 * z2) / 180.0 + (z2 * z2 * z2) / 2835.0 - (z2 ** 4) / 37800.0
        l0 = x2 / 6.0 - (x2 * x2) / 180.0 + (x2 * x2 * x2) / 2835.0 - (x2 ** 4) / 37800.0
        return l1 - l0

    hl = 0.5 * (log_phi(spin - a) + log_phi(spin + a + 1.0))
    return hl + 0.5 * (hl ** 2) + (hl ** 3) / 6.0 + (hl ** 4) / 24.0


def _canonical_svd_ops(cavity, k2: int, shells: int, p: int, driver: str):
    """Construct dressed horizon operators using canonical SVD polar unitary projection,
    phase-pivot gauge fixing, Rayleigh-quotient eigenvalues, and identity-split spectral projectors.
    """
    labels, groups, l_mat, z_mat, b_mat, d_mat = cavity.representation(k2, shells)
    x = np.pi / p
    spin = (k2 / 2.0 + 1j - 1.0) / 2.0
    n = len(labels)

    order = np.concatenate(groups)
    delta_blocks = []
    projectors = []
    max_svd_unitarity = 0.0

    for sel in groups:
        m_val = labels[sel[0]][1] / 2.0
        if len(sel) == 1:
            d_val = _dressing_m1_f64(np.array([d_mat[sel[0], sel[0]].real]), m_val, x, spin)[0]
            delta_blocks.append(np.array([[d_val]], dtype=np.complex128))
            projectors.append([np.ones((1, 1), dtype=np.complex128)])
            continue

        sub = d_mat[np.ix_(sel, sel)]
        if driver == "evr":
            vals, vec = linalg.eigh(sub, driver="evr")
        elif driver == "evx":
            vals, vec = linalg.eigh(sub, driver="evx")
        elif driver == "evd":
            vals, vec = np.linalg.eigh(sub)
        else:
            raise ValueError(f"unsupported driver {driver}")

        # Canonical SVD polar unitary projection: U_s @ Vh_s is the closest exact unitary to vec
        u_svd, _s_svd, vh_svd = linalg.svd(vec, full_matrices=False)
        vec = u_svd @ vh_svd
        unit_err = float(np.max(np.abs(vec.conj().T @ vec - np.eye(len(sel)))))
        max_svd_unitarity = max(max_svd_unitarity, unit_err)

        # Canonical phase-pivot gauge fixing per column
        piv = vec[np.argmax(np.abs(vec), axis=0), np.arange(vec.shape[1])]
        vec = vec * (piv.conj() / np.abs(piv))

        # Rayleigh-quotient eigenvalues on gauge-fixed canonical unitary basis
        vals_rq = np.real(np.einsum("ij,ij->j", vec.conj(), sub @ vec))
        coeffs = _dressing_m1_f64(vals_rq, m_val, x, spin)

        # Spectral-projector delta block: sum_j delta_j P_j (with I added analytically)
        blk_delta = (vec * coeffs) @ vec.conj().T
        delta_blocks.append(blk_delta)
        projectors.append([np.outer(vec[:, j], vec[:, j].conj()) for j in range(len(sel))])

    undo = np.argsort(order)
    delta_f = sparse.block_diag(delta_blocks, format="csr")[undo, :][:, undo]
    f_sp = sparse.eye(n, dtype=np.complex128, format="csr") + delta_f
    g_sp = f_sp.conj().T

    l_sp, z_sp, b_sp, d_sp = map(sparse.csr_matrix, (l_mat, z_mat, b_mat, d_mat))
    ops_sp = cavity.cartesian(
        (l_sp + 1j * b_sp) @ f_sp / 2.0,
        f_sp @ (l_sp.conj().T + 1j * b_sp.conj().T) / 2.0,
        (z_sp + 1j * d_sp) / 2.0,
        (l_sp - 1j * b_sp) @ g_sp / 2.0,
        g_sp @ (l_sp.conj().T - 1j * b_sp.conj().T) / 2.0,
        (z_sp - 1j * d_sp) / 2.0,
    )
    ops_pert = cavity.cartesian(
        (l_sp + 1j * b_sp) @ delta_f / 2.0,
        delta_f @ (l_sp.conj().T + 1j * b_sp.conj().T) / 2.0,
        sparse.csr_matrix((n, n), dtype=np.complex128),
        (l_sp - 1j * b_sp) @ delta_f.conj().T / 2.0,
        delta_f.conj().T @ (l_sp.conj().T - 1j * b_sp.conj().T) / 2.0,
        sparse.csr_matrix((n, n), dtype=np.complex128),
    )
    return {
        "ops": [op.toarray() for op in ops_sp],
        "ops_pert": [op.toarray() for op in ops_pert],
        "f": f_sp.toarray(),
        "delta_f": delta_f.toarray(),
        "projectors": projectors,
        "max_svd_unitarity": max_svd_unitarity,
    }


def _evaluate_one_k2(args: tuple[str, int, list[int], int]) -> dict:
    inputs_str, k2, exponents, dps = args
    inputs_root = Path(inputs_str)
    cavity = _ensure_cavity(inputs_root)
    shells = 17
    ctx = mp.mp.clone()
    ctx.dps = dps

    labels, groups, l_mp, z_mp, b_mp, d_mp = cavity.representation(k2, shells, ctx)
    n = len(labels)
    eigs = []
    max_mp_res = ctx.zero
    max_mp_unit = ctx.zero

    for sel in groups:
        blk = ctx.matrix([[d_mp[i, j] for j in sel] for i in sel])
        vals, vecs = tridiag_jacobi_eigh_mp(ctx, blk)
        diff = blk * vecs - vecs * ctx.diag(vals)
        u_err = vecs.H * vecs - ctx.eye(len(sel))
        for r in range(len(sel)):
            for c in range(len(sel)):
                if abs(diff[r, c]) > max_mp_res:
                    max_mp_res = abs(diff[r, c])
                if abs(u_err[r, c]) > max_mp_unit:
                    max_mp_unit = abs(u_err[r, c])
        eigs.append((sel, ctx.mpf(labels[sel[0]][1]) / 2, vals, vecs))

    lp_b = _sparse_nz(l_mp + 1j * b_mp)
    lm_b = _sparse_nz(l_mp - 1j * b_mp)
    lhp_bh = _sparse_nz(l_mp.H + 1j * b_mp.H)
    lhm_bh = _sparse_nz(l_mp.H - 1j * b_mp.H)
    az_np = _sp_to_np(_sparse_nz((z_mp + 1j * d_mp) / 2), n)
    bz_np = _sp_to_np(_sparse_nz((z_mp - 1j * d_mp) / 2), n)
    spin_mp = (ctx.mpf(k2) / 2 + 1j - 1) / 2

    area_rows = []
    for exp in exponents:
        area = 2 ** exp
        p = area // 4 + 2
        x_mp = ctx.pi / p

        def phi_mp(y):
            return (ctx.sinh(x_mp * y) / (x_mp * y) if y else ctx.one) * x_mp / ctx.sinh(x_mp)

        def dressing_m1_mp(w, m_val):
            a = (m_val + 1j * w) / 2
            return ctx.sqrt(phi_mp(spin_mp - a) * phi_mp(spin_mp + a + 1)) - ctx.one

        f_rows = {}
        g_rows = {}
        df_rows = {}
        dg_rows = {}
        df_np = np.zeros((n, n), dtype=np.complex128)
        mp_projs = []

        for sel, m_val, vals, vecs in eigs:
            coeffs = [dressing_m1_mp(w, m_val) for w in vals]
            fb = vecs * ctx.diag(coeffs) * vecs.H
            for r_i, i in enumerate(sel):
                for c_j, j in enumerate(sel):
                    dv = fb[r_i, c_j]
                    v_tot = dv + (ctx.one if i == j else ctx.zero)
                    df_np[i, j] = complex(dv)
                    if dv != 0:
                        df_rows.setdefault(i, []).append((j, dv))
                        dg_rows.setdefault(j, []).append((i, dv.conjugate()))
                    if v_tot != 0:
                        f_rows.setdefault(i, []).append((j, v_tot))
                        g_rows.setdefault(j, []).append((i, v_tot.conjugate()))
            # Save 60-dps spectral projectors rounded to complex128 for projector gauge comparison
            vecs_np = np.array([[complex(vecs[r, c]) for c in range(len(sel))] for r in range(len(sel))], dtype=np.complex128)
            mp_projs.append([np.outer(vecs_np[:, j], vecs_np[:, j].conj()) for j in range(len(sel))])

        ea = _sp_to_np(_sp_mul_left(lp_b, f_rows), n) / 2.0
        fa = _sp_to_np(_sp_mul_right(f_rows, lhp_bh), n) / 2.0
        eb = _sp_to_np(_sp_mul_left(lm_b, g_rows), n) / 2.0
        fb_op = _sp_to_np(_sp_mul_right(g_rows, lhm_bh), n) / 2.0
        ref_ops = cavity.cartesian(ea, fa, az_np, eb, fb_op, bz_np)

        ea_d = _sp_to_np(_sp_mul_left(lp_b, df_rows), n) / 2.0
        fa_d = _sp_to_np(_sp_mul_right(df_rows, lhp_bh), n) / 2.0
        eb_d = _sp_to_np(_sp_mul_left(lm_b, dg_rows), n) / 2.0
        fb_d = _sp_to_np(_sp_mul_right(dg_rows, lhm_bh), n) / 2.0
        zeros_n = np.zeros((n, n), dtype=np.complex128)
        ref_pert = cavity.cartesian(ea_d, fa_d, zeros_n, eb_d, fb_d, zeros_n)
        ref_f = np.eye(n, dtype=np.complex128) + df_np

        # 1. Raw PR #98 cross-driver reproduction (evr sparse vs evd dense)
        raw_evr = [op.toarray() for op in cavity.floating_ops(k2, shells, p, True, across_drivers=True)]
        raw_evd = cavity.floating_ops(k2, shells, p, False)

        # 2. Canonical SVD + spectral-projector + identity-split across 3 drivers
        can_evr = _canonical_svd_ops(cavity, k2, shells, p, "evr")
        can_evd = _canonical_svd_ops(cavity, k2, shells, p, "evd")
        can_evx = _canonical_svd_ops(cavity, k2, shells, p, "evx")

        def max_abs_list(a, b):
            return [float(np.max(np.abs(x - y))) for x, y in zip(a, b)]

        def max_rel_list(a, b):
            return [float(np.max(np.abs(x - y)) / max(float(np.max(np.abs(y))), 1e-300)) for x, y in zip(a, b)]

        raw_evr_vs_evd = max_abs_list(raw_evr, raw_evd)
        raw_evr_vs_mp = max_abs_list(raw_evr, ref_ops)
        raw_evd_vs_mp = max_abs_list(raw_evd, ref_ops)

        uni_evr_vs_evd = max_abs_list(can_evr["ops"], can_evd["ops"])
        uni_evr_vs_evx = max_abs_list(can_evr["ops"], can_evx["ops"])
        uni_evr_vs_mp_abs = max_abs_list(can_evr["ops"], ref_ops)
        uni_evd_vs_mp_abs = max_abs_list(can_evd["ops"], ref_ops)
        uni_evr_vs_mp_rel = max_rel_list(can_evr["ops"], ref_ops)
        uni_evd_vs_mp_rel = max_rel_list(can_evd["ops"], ref_ops)
        uni_evx_vs_mp_rel = max_rel_list(can_evx["ops"], ref_ops)

        pert_evr_vs_mp = max_abs_list(can_evr["ops_pert"], ref_pert)
        pert_evd_vs_mp = max_abs_list(can_evd["ops_pert"], ref_pert)

        proj_evr_vs_evd = max(
            float(np.max(np.abs(pa - pb)))
            for ga, gb in zip(can_evr["projectors"], can_evd["projectors"])
            for pa, pb in zip(ga, gb)
        )
        proj_evr_vs_mp = max(
            float(np.max(np.abs(pa - pb)))
            for ga, gb in zip(can_evr["projectors"], mp_projs)
            for pa, pb in zip(ga, gb)
        )

        area_rows.append({
            "A": area,
            "exponent": exp,
            "p": p,
            "k2": k2,
            "dim": n,
            "matrices": 6,
            "skipped": 0,
            "mpmath_dps": dps,
            "mp60_eigen_residual": float(max_mp_res),
            "mp60_unitarity_defect": float(max_mp_unit),
            "raw_evr_vs_evd_per_op": raw_evr_vs_evd,
            "raw_evr_vs_evd_max": max(raw_evr_vs_evd),
            "raw_evr_vs_mp60_max_abs": max(raw_evr_vs_mp),
            "raw_evd_vs_mp60_max_abs": max(raw_evd_vs_mp),
            "unified_evr_vs_evd_per_op": uni_evr_vs_evd,
            "unified_evr_vs_evd_max": max(uni_evr_vs_evd),
            "unified_evr_vs_evx_max": max(uni_evr_vs_evx),
            "unified_evr_vs_mp60_max_abs": max(uni_evr_vs_mp_abs),
            "unified_evd_vs_mp60_max_abs": max(uni_evd_vs_mp_abs),
            "unified_evr_vs_mp60_max_rel": max(uni_evr_vs_mp_rel),
            "unified_evd_vs_mp60_max_rel": max(uni_evd_vs_mp_rel),
            "unified_evx_vs_mp60_max_rel": max(uni_evx_vs_mp_rel),
            "dressing_evr_vs_mp60_max_abs": float(np.max(np.abs(can_evr["f"] - ref_f))),
            "dressing_evd_vs_mp60_max_abs": float(np.max(np.abs(can_evd["f"] - ref_f))),
            "perturbation_evr_vs_mp60_max_abs": max(pert_evr_vs_mp),
            "perturbation_evd_vs_mp60_max_abs": max(pert_evd_vs_mp),
            "projector_evr_vs_evd_max_abs": proj_evr_vs_evd,
            "projector_evr_vs_mp60_max_abs": proj_evr_vs_mp,
            "svd_unitarity_defect": max(
                can_evr["max_svd_unitarity"],
                can_evd["max_svd_unitarity"],
                can_evx["max_svd_unitarity"],
            ),
        })

    return {"k2": k2, "dim": n, "rows": area_rows}


def run(inputs_root: Path, *, max_workers: int = 2, dps: int = 60) -> dict:
    exponents = [21, 22]
    tasks = [(str(inputs_root), k2, exponents, dps) for k2 in (4, 1)]
    if max_workers > 1:
        with ProcessPoolExecutor(max_workers=min(max_workers, 2)) as pool:
            parts = list(pool.map(_evaluate_one_k2, tasks))
    else:
        parts = [_evaluate_one_k2(t) for t in tasks]

    rows = [r for part in parts for r in part["rows"]]
    rows.sort(key=lambda r: (r["exponent"], -r["k2"]))

    return {
        "stage": "b4a_blas_svd",
        "mpmath_dps": dps,
        "areas_checked": [2 ** e for e in exponents],
        "dims_checked": [396, 342],
        "matrices_compared": sum(r["matrices"] for r in rows),
        "skipped": sum(r["skipped"] for r in rows),
        "raw_max_evr_vs_evd": max(r["raw_evr_vs_evd_max"] for r in rows),
        "unified_max_evr_vs_evd": max(r["unified_evr_vs_evd_max"] for r in rows),
        "unified_max_evr_vs_evx": max(r["unified_evr_vs_evx_max"] for r in rows),
        "unified_max_rel_vs_mp60": max(
            max(r["unified_evr_vs_mp60_max_rel"], r["unified_evd_vs_mp60_max_rel"], r["unified_evx_vs_mp60_max_rel"])
            for r in rows
        ),
        "dressing_max_abs_vs_mp60": max(
            max(r["dressing_evr_vs_mp60_max_abs"], r["dressing_evd_vs_mp60_max_abs"]) for r in rows
        ),
        "perturbation_max_abs_vs_mp60": max(
            max(r["perturbation_evr_vs_mp60_max_abs"], r["perturbation_evd_vs_mp60_max_abs"]) for r in rows
        ),
        "max_svd_unitarity_defect": max(r["svd_unitarity_defect"] for r in rows),
        "mp60_max_eigen_residual": max(r["mp60_eigen_residual"] for r in rows),
        "reduction_factor_evr_vs_evd": (
            max(r["raw_evr_vs_evd_max"] for r in rows)
            / max(max(r["unified_evr_vs_evd_max"] for r in rows), 1e-300)
        ),
        "rows": rows,
    }


if __name__ == "__main__":
    root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2]
    print(json.dumps(run(root), indent=2, sort_keys=True, allow_nan=False))
