"""Route 4 (Wave 2): 512-bit Spin-Cap Resolution & True Finite Spin-Cap 60-Digit Graviton Test.

Experiments:
  - Task 4W-1 (Continuum m^2 in [1,25] Spin-Cap Threshold at 512-bit SDPB, 1500 iters):
      Resolves Wave 1's d_max=18, J_cap=30 maxIterations exceeded and pins down exact J_crit
      for d_max in {18, 22, 24}.
  - Task 4W-2 (Sublinear Trajectory Scaling extended to d_max = 24, 512-bit SDPB):
      Checks discrete J_max(n) = floor(2 + 2 n^sigma) at sigma in {0.50, 0.75, 0.90, 1.00}
      with and without the spin-60 heavy UV tail.
  - Task 4W-3 (CRITICAL FIX: True Finite Spin-Cap Graviton-Coupled Test, Pure 60-Digit mpmath -> 256-bit SDPB):
      Unlike Wave 1 Exp 4A-3 (which omitted finite-b and had no small-J vs large-J comparison across
      R and p_IR), tests genuine finite spin caps J_cap in {0, 2, 4, 6, 8, 12, 16, 24, 40} strictly
      on 4D discrete massive exchanges (NO b_grid, NO m->inf asymptotics) vs unbounded control j_cap=-1
      (J<=60 + b_grid + b->inf), across (R, p_ir) in {(4, 0.01), (6, 0.03), (6, 0.01), (6, 0.003), (8, 0.01)}.

Run via:
  modal run exploratory/nonstring_4d_graviton/finish_line/modal_route4_wave2.py
"""

from __future__ import annotations

import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import modal

THIS_DIR = Path(__file__).resolve().parent
for _p in (str(THIS_DIR), "/root"):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from sdpb_utils import (  # noqa: E402
    ART_DIR,
    run_sdpb_pmp,
    sdpb_image,
    select_indep_cols_modp,
    vol,
)

app = modal.App("nonstring-4d-graviton-route4-wave2")


# ---------------------------------------------------------------------------
# 1. Exact Rational Crossing Algebra & 512-bit Continuum/Sublinear Tasks
# ---------------------------------------------------------------------------


def _geg_d4_r_frac(J: int, r: int) -> Fraction:
    if r < 0 or r > J:
        return Fraction(0)
    acc = Fraction(1)
    for k in range(r):
        acc *= Fraction((J + 1 + k) * (J - k), (k + 1) ** 2)
    return acc


def _k_num_frac(p: int, q: int, J: int) -> Fraction:
    d = p + q
    acc = Fraction(0)
    for r in range(min(q, J) + 1):
        djr = _geg_d4_r_frac(J, r)
        mult = Fraction(1) if r == q else Fraction(0)
        k_st = d - r
        if k_st >= p:
            sgn = -1 if (k_st % 2 == 1) else 1
            mult += sgn * Fraction(math.comb(k_st, p))
        acc += mult * djr
    return acc


def build_null_pairs(d_max: int, d_min: int = 3, q_min: int = 0) -> List[Tuple[int, int]]:
    return [
        (p, q)
        for d in range(d_min, d_max + 1)
        for p in range(d // 2 + 1, d + 1)
        for q in (d - p,)
        if p > q and q >= q_min
    ]


def _frac_to_str(c: Fraction, digits: int = 140) -> str:
    import mpmath as mp
    if c == 0:
        return "0"
    if c.denominator == 1:
        return str(c.numerator)
    with mp.workdps(digits + 20):
        return mp.nstr(mp.mpf(c.numerator) / mp.mpf(c.denominator), n=digits, strip_zeros=True)


def _poly_frac_to_str(coeffs: Sequence[Fraction], digits: int = 140) -> List[str]:
    out = [_frac_to_str(c, digits=digits) for c in coeffs]
    while len(out) > 1 and out[-1] == "0":
        out.pop()
    return out


def _compose_m2_on_interval_1_25(deg_pow: int, d_max: int) -> List[Fraction]:
    a_k = deg_pow
    b_k = d_max - deg_pow
    poly = [Fraction(1)]
    for _ in range(a_k):
        nxt = [Fraction(0)] * (len(poly) + 1)
        for i, v in enumerate(poly):
            nxt[i] += v
            nxt[i + 1] += v
        poly = nxt
    for _ in range(b_k):
        nxt = [Fraction(0)] * (len(poly) + 1)
        for i, v in enumerate(poly):
            nxt[i] += v
            nxt[i + 1] += 25 * v
        poly = nxt
    return poly


@app.function(image=sdpb_image, cpu=16.0, memory=32768, max_containers=16, timeout=3600)
def solve_spincap_512_task(args: Tuple[int, int, int, int]) -> Dict[str, Any]:
    """Continuum m^2 in [1, 25] 512-bit SDPB (1500 iters) pinning down J_crit(18, 22, 24)."""
    d_max, q_min, j_min, j_cap = args
    cand_pairs = build_null_pairs(d_max=d_max, d_min=3, q_min=q_min)
    int_polys = [_compose_m2_on_interval_1_25(k, d_max) for k in range(d_max + 1)]
    poly_g00 = int_polys[0]
    poly_g10 = int_polys[2]
    J_list = list(range(j_min, j_cap + 1, 2))

    def _flat_col(poly_fn) -> List[Fraction]:
        rows: List[Fraction] = []
        for J in J_list:
            pvec = poly_fn(J)
            rows.extend(list(pvec) + [Fraction(0)] * (d_max + 1 - len(pvec)))
        return rows

    cols_rank = [_flat_col(lambda _J: [-c for c in poly_g00])]
    for p, q in cand_pairs:
        d = p + q
        cols_rank.append(_flat_col(lambda J, pp=p, qq=q, dd=d: [
            Fraction(1, 2) * (_k_num_frac(pp, qq, J) - _k_num_frac(qq, pp, J)) * c for c in int_polys[dd]
        ]))
    kept_idxs = select_indep_cols_modp(cols_rank, n_fixed=1)
    pairs = [cand_pairs[i - 1] for i in kept_idxs]

    def run_dir(sgn: int) -> Dict[str, Any]:
        dim_z = 2 + len(pairs)
        norm = ["0"] * dim_z
        norm[0] = "1"
        obj = ["0"] * dim_z
        obj[1] = "1"
        pmp_blocks = []
        for J in J_list:
            vecs: List[List[Fraction]] = [[sgn * c for c in poly_g10], [-c for c in poly_g00]]
            for p, q in pairs:
                d = p + q
                coeff = Fraction(1, 2) * (_k_num_frac(p, q, J) - _k_num_frac(q, p, J))
                vecs.append([coeff * c for c in int_polys[d]])
            pmp_blocks.append({
                "prefactor": {"base": "0.5", "constant": "1", "poles": []},
                "polynomials": [[[_poly_frac_to_str(v, digits=140) for v in vecs]]],
            })
        pmp = {"objective": obj, "normalization": norm, "PositiveMatrixWithPrefactorArray": pmp_blocks}
        res = run_sdpb_pmp(
            pmp,
            precision=512,
            n_procs=16,
            max_iterations=1500,
            duality_gap_tol="1e-20",
            primal_err_tol="1e-20",
            dual_err_tol="1e-20",
            detect_dual_jump=False,
            tag=f"r4w2_d{d_max}_q{q_min}_j{j_cap}_s{sgn}",
        )
        term = res.get("terminateReason", "")
        opt_ok = bool(res["ok"] and ("optimal" in term.lower()) and res["dualObjective_float"] is not None)
        val = (float(res["dualObjective_float"]) if sgn > 0 else -float(res["dualObjective_float"])) if opt_ok else None
        return {"feasible": opt_ok, "val": val, "term": term, "dt": res.get("elapsed_sec")}

    r_lo = run_dir(+1)
    r_hi = run_dir(-1) if r_lo["feasible"] else {"feasible": False, "val": None, "term": r_lo["term"], "dt": 0.0}
    return {
        "d_max": d_max,
        "q_min": q_min,
        "j_min": j_min,
        "j_cap": j_cap,
        "n_indep_nulls": len(pairs),
        "feasible": bool(r_lo["feasible"] and r_hi["feasible"]),
        "g10_over_g00": [r_lo["val"], r_hi["val"]] if (r_lo["feasible"] and r_hi["feasible"]) else None,
        "term_lo": r_lo["term"],
        "term_hi": r_hi["term"],
        "elapsed_sec": round(float(r_lo["dt"] or 0.0) + float(r_hi["dt"] or 0.0), 2),
    }


@app.function(image=sdpb_image, cpu=16.0, memory=32768, max_containers=16, timeout=3600)
def solve_sublinear_d24_task(args: Tuple[int, float, bool]) -> Dict[str, Any]:
    """Extend Exp 4A-2 sublinear trajectory J_max(n)=floor(2+2n^sigma) to d_max=24 at 512 bits."""
    d_max, sigma, with_tail = args
    cand_pairs = build_null_pairs(d_max=d_max, d_min=3, q_min=0)
    cols: List[Tuple[Fraction, int]] = []
    for n in range(1, 26):
        Jm = min(40, int(math.floor(2 + 2.0 * (float(n) ** sigma))))
        for J in range(0, Jm + 1, 2):
            cols.append((Fraction(n), J))
    if with_tail:
        for m2_i in (26, 28, 30, 33, 36, 40):
            for J in range(0, 41, 2):
                cols.append((Fraction(m2_i), J))

    col_vecs: List[List[Fraction]] = [[Fraction(-1) for _ in cols]]
    for p, q in cand_pairs:
        d = p + q
        col_vecs.append([
            Fraction(1, 2) * (_k_num_frac(p, q, J) - _k_num_frac(q, p, J)) / (m2_f ** d)
            for m2_f, J in cols
        ])
    kept_idxs = select_indep_cols_modp(col_vecs, n_fixed=1)
    pairs = [cand_pairs[i - 1] for i in kept_idxs]

    def run_dir(sgn: int) -> Dict[str, Any]:
        dim_z = 2 + len(pairs)
        norm = ["0"] * dim_z
        norm[0] = "1"
        obj = ["0"] * dim_z
        obj[1] = "1"
        pmp_blocks = []
        for m2_f, J in cols:
            c_g00 = Fraction(1)
            c_g10 = Fraction(1) / (m2_f ** 2)
            row_vals: List[Fraction] = [sgn * c_g10, -c_g00]
            for p, q in pairs:
                d = p + q
                diff = Fraction(1, 2) * (_k_num_frac(p, q, J) - _k_num_frac(q, p, J)) / (m2_f ** d)
                row_vals.append(diff)
            pmp_blocks.append({
                "prefactor": {"base": "0.5", "constant": "1", "poles": []},
                "polynomials": [[[[_frac_to_str(v, digits=140)] for v in row_vals]]],
            })
        pmp = {"objective": obj, "normalization": norm, "PositiveMatrixWithPrefactorArray": pmp_blocks}
        res = run_sdpb_pmp(
            pmp,
            precision=512,
            n_procs=16,
            max_iterations=1200,
            duality_gap_tol="1e-20",
            primal_err_tol="1e-20",
            dual_err_tol="1e-20",
            detect_dual_jump=False,
            tag=f"r4w2_sub_d{d_max}_s{int(sigma*100)}",
        )
        term = res.get("terminateReason", "")
        opt_ok = bool(res["ok"] and ("optimal" in term.lower()) and res["dualObjective_float"] is not None)
        val = (float(res["dualObjective_float"]) if sgn > 0 else -float(res["dualObjective_float"])) if opt_ok else None
        return {"feasible": opt_ok, "val": val, "term": term}

    r_lo = run_dir(+1)
    r_hi = run_dir(-1) if r_lo["feasible"] else {"feasible": False, "val": None, "term": r_lo["term"]}
    return {
        "d_max": d_max,
        "sigma": sigma,
        "with_tail": with_tail,
        "feasible": bool(r_lo["feasible"] and r_hi["feasible"]),
        "g10_over_g00": [r_lo["val"], r_hi["val"]] if (r_lo["feasible"] and r_hi["feasible"]) else None,
        "term_lo": r_lo["term"],
        "term_hi": r_hi["term"],
    }


# ---------------------------------------------------------------------------
# 2. Task 4W-3: Pure 60-Digit Finite Spin-Cap Graviton-Coupled Test
# ---------------------------------------------------------------------------


def _legendre_nodes_weights_mp(edges_str: Sequence[str], npts: Sequence[int]) -> Tuple[List[Any], List[Any]]:
    import mpmath as mp
    from scipy.special import roots_legendre

    cache: Dict[int, Tuple[List[Any], List[Any]]] = {}
    ps_mp, ws_mp = [], []
    for ae_s, be_s, ne in zip(edges_str[:-1], edges_str[1:], npts):
        if ne not in cache:
            xs_init, _ = roots_legendre(ne)
            nn = mp.mpf(ne)
            xp_l, wp_l = [], []
            for xf in xs_init:
                x = mp.mpf(repr(float(xf)))
                for _ in range(4):
                    p0, p1 = mp.mpf(1), x
                    for k in range(1, ne):
                        p2 = ((2 * k + 1) * x * p1 - k * p0) / (k + 1)
                        p0, p1 = p1, p2
                    dp = nn * (p0 - x * p1) / (1 - x * x)
                    x = x - p1 / dp
                p0, p1 = mp.mpf(1), x
                for k in range(1, ne):
                    p2 = ((2 * k + 1) * x * p1 - k * p0) / (k + 1)
                    p0, p1 = p1, p2
                dp = nn * (p0 - x * p1) / (1 - x * x)
                xp_l.append(x)
                wp_l.append(2 / ((1 - x * x) * dp * dp))
            cache[ne] = (xp_l, wp_l)
        a_m, b_m = mp.mpf(ae_s), mp.mpf(be_s)
        hl, hs = (b_m - a_m) / 2, (b_m + a_m) / 2
        for x, w in zip(*cache[ne]):
            ps_mp.append(hl * x + hs)
            ws_mp.append(hl * w)
    return ps_mp, ws_mp


def _jacobi_table_mp(n_max: int, alpha: int, beta: int, xs: List[Any]) -> List[List[Any]]:
    import mpmath as mp
    one = mp.mpf(1)
    a, b = mp.mpf(alpha), mp.mpf(beta)
    rows: List[List[Any]] = [[one for _ in xs]]
    if n_max == 0:
        return rows
    c0, c1 = (a - b) / 2, (a + b + 2) / 2
    rows.append([c0 + c1 * x for x in xs])
    for n in range(1, n_max):
        nn = mp.mpf(n)
        d = 2 * (nn + 1) * (nn + a + b + 1) * (2 * nn + a + b)
        cA = (2 * nn + a + b + 1) * (a * a - b * b)
        cB = (2 * nn + a + b) * (2 * nn + a + b + 1) * (2 * nn + a + b + 2)
        cC = 2 * (nn + a) * (nn + b) * (2 * nn + a + b + 2)
        p2, p1 = rows[-2], rows[-1]
        rows.append([((cA + cB * x) * p1[i] - cC * p2[i]) / d for i, x in enumerate(xs)])
    return rows


def _qr_null_space_mp(eq_rows_mp: List[List[Any]], Nvar: int) -> List[List[Any]]:
    import mpmath as mp
    row_basis: List[List[Any]] = []
    for rw in eq_rows_mp:
        v = list(rw)
        for q in row_basis:
            proj = sum(v[i] * q[i] for i in range(Nvar))
            v = [v[i] - proj * q[i] for i in range(Nvar)]
        nv = mp.sqrt(sum(vi * vi for vi in v))
        if nv > mp.mpf("1e-45"):
            row_basis.append([vi / nv for vi in v])

    cols: List[List[Any]] = []
    for k in range(Nvar):
        e = [mp.mpf(1 if i == k else 0) for i in range(Nvar)]
        for q in row_basis:
            proj = sum(e[i] * q[i] for i in range(Nvar))
            e = [e[i] - proj * q[i] for i in range(Nvar)]
        for q in cols:
            proj = sum(e[i] * q[i] for i in range(Nvar))
            e = [e[i] - proj * q[i] for i in range(Nvar)]
        nv = mp.sqrt(sum(ei * ei for ei in e))
        if nv > mp.mpf("1e-35"):
            cols.append([ei / nv for ei in e])
    return cols


@app.function(image=sdpb_image, cpu=16.0, memory=32768, max_containers=16, timeout=3600)
def run_true_finite_spincap_graviton_task(args: Tuple[int, float]) -> Dict[str, Any]:
    """Pure 60-digit mpmath -> 256-bit SDPB finite spin-cap test on [h1, h3, fwd3] vs unbounded control.

    Evaluates genuine finite spin caps j_cap in {0, 2, 4, 6, 8, 12, 16, 24, 40} strictly on massive
    exchanges J <= j_cap (NO b_grid or m->inf asymptotics), contrasted against j_cap=-1 (J<=60 + b_grid
    + m->inf asymptotics).
    """
    import mpmath as mp
    import numpy as np

    R, p_ir_f = args
    t0 = time.time()
    mp.mp.dps = 60
    zero, one, two = mp.mpf(0), mp.mpf(1), mp.mpf(2)
    p_max = mp.mpf("0.85")
    p_ir = mp.mpf(repr(p_ir_f))
    n_p = R + 1
    Nvar = 2 * n_p + 1

    ps, ws = _legendre_nodes_weights_mp(["0", "0.05", "0.25", "0.45", "0.65", "0.85"], [32, 48, 48, 48, 48])
    nq = len(ps)
    meas = [ps[i] * ws[i] for i in range(nq)]
    p2 = [ps[i] * ps[i] for i in range(nq)]
    u_mp = [two * ps[i] / p_max - one for i in range(nq)]
    P_leg = _jacobi_table_mp(R, 0, 0, u_mp)
    Phi = [[((p_max - ps[i]) ** 4) * P_leg[r][i] for i in range(nq)] for r in range(n_p)]

    def _dot(a, b):
        return sum(a[i] * b[i] for i in range(nq))

    v_pole = [zero] * Nvar
    w_pole = [meas[i] / (p2[i] + p_ir * p_ir) for i in range(nq)]
    v_g0 = [zero] * Nvar
    v_g2 = [zero] * Nvar
    for r in range(n_p):
        v_pole[r] = _dot(Phi[r], w_pole)
        v_g0[r] = _dot(Phi[r], [meas[i] * p2[i] * p2[i] for i in range(nq)])
        v_g0[n_p + r] = _dot(Phi[r], meas)
        v_g2[r] = _dot(Phi[r], [meas[i] * 2 * (p2[i] ** 4) for i in range(nq)])
        v_g2[n_p + r] = _dot(Phi[r], [meas[i] * 2 * (p2[i] ** 2) for i in range(nq)])
    v_g0[-1] = one

    Q_cols = _qr_null_space_mp([v_g2], Nvar)
    n_free = len(Q_cols)

    def proj_vec(rw):
        return [sum(rw[i] * col[i] for i in range(Nvar)) for col in Q_cols]

    def fmt_z_row(z_rw):
        return "[" + ",".join('["0"]' if x == zero else f'["{mp.nstr(x, n=50, strip_zeros=True)}"]' for x in z_rw) + "]"

    def rnorm_mp(rw):
        s2 = sum(x * x for x in rw)
        nv = mp.sqrt(s2) if s2 > zero else zero
        fl = mp.mpf("1e-12")
        sc = nv if nv > fl else fl
        return [x / sc for x in rw]

    obj_z = [-x for x in proj_vec(v_pole)]
    norm_z = [-x for x in proj_vec(v_g0)]
    obj_str = json.dumps(["0" if x == zero else mp.nstr(x, n=50, strip_zeros=True) for x in obj_z])
    norm_str = json.dumps(["0" if x == zero else mp.nstr(x, n=50, strip_zeros=True) for x in norm_z])

    # Precompute discrete spin-labeled blocks (m^2 in geomspace(1, 2000, 60)) up to J=60 once in 60-digit mpmath!
    m2_grid = np.geomspace(1.0, 2000.0, 60)
    rows_by_spin: Dict[int, List[str]] = {J: [] for J in range(0, 61)}

    rf = [zero] * Nvar
    rf[-1] = one
    fwd_block = f'{{"prefactor":{{"base":"0.5","constant":"1","poles":[]}},"polynomials":[[{fmt_z_row(proj_vec(rf))}]]}}'

    for m2f in m2_grid:
        m2 = mp.mpf(repr(float(m2f)))
        z = [one - two * p2[i] / m2 for i in range(nq)]
        dmp = [m2 - p2[i] for i in range(nq)]
        m3, m4, m5 = m2 ** 3, m2 ** 4, m2 ** 5
        t00 = _jacobi_table_mp(60, 0, 0, z)
        t08 = _jacobi_table_mp(56, 0, 8, z)
        w1_0 = [(m3 / (m2 * m2 * dmp[i])) * meas[i] for i in range(nq)]
        w3_0 = [(m3 / m5) * meas[i] for i in range(nq)]
        w1_4 = [(m3 * (dmp[i] ** 2) / m5) * meas[i] for i in range(nq)]
        w3_4 = [(m3 / (m4 * dmp[i])) * meas[i] for i in range(nq)]
        kf = m3 / m5
        for J in range(0, 61):
            if J % 2 == 0:
                pj = t00[J]
                rs = [zero] * Nvar
                for r in range(n_p):
                    rs[r] = sum(pj[i] * w1_0[i] * Phi[r][i] for i in range(nq))
                    rs[n_p + r] = sum(pj[i] * w3_0[i] * Phi[r][i] for i in range(nq))
                rs[-1] = kf
                rows_by_spin[J].append(f'{{"prefactor":{{"base":"0.5","constant":"1","poles":[]}},"polynomials":[[{fmt_z_row(proj_vec(rnorm_mp(rs)))}]]}}')
                if J >= 4:
                    p08 = t08[J - 4]
                    rt = [zero] * Nvar
                    for r in range(n_p):
                        rt[r] = sum(p08[i] * w1_4[i] * Phi[r][i] for i in range(nq))
                        rt[n_p + r] = sum(p08[i] * w3_4[i] * Phi[r][i] for i in range(nq))
                    rt[-1] = kf
                    rows_by_spin[J].append(f'{{"prefactor":{{"base":"0.5","constant":"1","poles":[]}},"polynomials":[[{fmt_z_row(proj_vec(rnorm_mp(rt)))}]]}}')
            elif J >= 5:
                p08 = t08[J - 4]
                r4o = [zero] * Nvar
                for r in range(n_p):
                    r4o[r] = sum(p08[i] * w1_4[i] * Phi[r][i] for i in range(nq))
                    r4o[n_p + r] = sum(p08[i] * w3_4[i] * Phi[r][i] for i in range(nq))
                r4o[-1] = kf
                rows_by_spin[J].append(f'{{"prefactor":{{"base":"0.5","constant":"1","poles":[]}},"polynomials":[[{fmt_z_row(proj_vec(rnorm_mp(r4o)))}]]}}')

    # Unbounded impact-parameter & asymptotic rows (used ONLY for j_cap == -1 control!)
    unbounded_extra: List[str] = []
    for bv_f in np.unique(np.concatenate([np.linspace(0.0, 40.0, 36), np.geomspace(40.0, 350.0, 24)])):
        bv = mp.mpf(repr(float(bv_f)))
        j0_v = [mp.besselj(0, bv * ps[i]) for i in range(nq)]
        rb = [zero] * Nvar
        for r in range(n_p):
            rb[r] = sum(j0_v[i] * meas[i] * Phi[r][i] for i in range(nq))
        unbounded_extra.append(f'{{"prefactor":{{"base":"0.5","constant":"1","poles":[]}},"polynomials":[[{fmt_z_row(proj_vec(rnorm_mp(rb)))}]]}}')
    dp0 = [((-1) ** (r - 1)) * (p_max ** 3) * (4 + r * (r + 1)) for r in range(n_p)]
    for bv_f in (250.0, 1000.0, 1e6):
        ib3 = one / (mp.mpf(repr(bv_f)) ** 3)
        for im_f in [0.0] + list(np.geomspace(1e-6, 1.0, 10)):
            im = mp.mpf(repr(float(im_f)))
            ra = [zero] * Nvar
            for r in range(n_p):
                ra[r] = -ib3 * dp0[r]
                ra[n_p + r] = -ib3 * im * im * dp0[r]
            ra[-1] = im * im
            unbounded_extra.append(f'{{"prefactor":{{"base":"0.5","constant":"1","poles":[]}},"polynomials":[[{fmt_z_row(proj_vec(rnorm_mp(ra)))}]]}}')

    out_rows: List[Dict[str, Any]] = []
    for j_cap in (0, 2, 4, 6, 8, 12, 16, 24, 40, -1):
        j_lim = 60 if j_cap < 0 else j_cap
        parts = [fwd_block]
        for J in range(0, j_lim + 1):
            parts.extend(rows_by_spin[J])
        if j_cap < 0:
            parts.extend(unbounded_extra)
        n_blk = len(parts)
        raw_json = f'{{"objective":{obj_str},"normalization":{norm_str},"PositiveMatrixWithPrefactorArray":[{",".join(parts)}]}}'
        rsdp = run_sdpb_pmp(
            {},
            precision=256,
            n_procs=16,
            max_iterations=500,
            duality_gap_tol="1e-18",
            primal_err_tol="1e-18",
            dual_err_tol="1e-18",
            detect_dual_jump=False,
            tag=f"r4w2_grav_R{R}_p{p_ir_f}_j{j_cap}",
            pmp_raw_json=raw_json,
            n_blocks_override=n_blk,
        )
        term = rsdp.get("terminateReason", "")
        opt_ok = bool(rsdp["ok"] and ("optimal" in term.lower()) and rsdp["dualObjective_float"] is not None)
        val = (-float(rsdp["dualObjective_float"])) if opt_ok else None
        eq_err_mp = None
        if opt_ok and len(rsdp.get("z", [])) == n_free:
            z_opt = rsdp["z"]
            c_mp = [sum(z_opt[k] * Q_cols[k][i] for k in range(n_free)) for i in range(Nvar)]
            eq_err_mp = float(abs(sum(v_g2[i] * c_mp[i] for i in range(Nvar))))
        out_rows.append({
            "R": R,
            "p_ir": p_ir_f,
            "j_cap": j_cap,
            "includes_b_continuum": (j_cap < 0),
            "feasible": opt_ok,
            "g0_max_2fn": val,
            "eq_err_mp": eq_err_mp,
            "terminateReason": term,
        })
        print(f"  [GravSpin R={R} p_ir={p_ir_f:.3f} j_cap={j_cap:2d}] feas={opt_ok} val={val} eq_mp={eq_err_mp} term={term}", flush=True)

    return {"R": R, "p_ir": p_ir_f, "rows": out_rows, "elapsed_sec": round(time.time() - t0, 2)}


@app.function(image=sdpb_image, cpu=4.0, memory=8192, timeout=600, volumes={"/results": vol})
def save_route4_w2_volume(payload: Dict[str, Any]) -> str:
    path = "/results/route4_wave2_results.json"
    with open(path, "w") as f:
        json.dump(payload, f, indent=2)
    vol.commit()
    return path


@app.local_entrypoint()
def main():
    t0 = time.time()
    ART_DIR.mkdir(parents=True, exist_ok=True)

    spincap_jobs: List[Tuple[int, int, int, int]] = (
        [(18, 0, 0, jc) for jc in (18, 20, 24, 30)]
        + [(18, 1, 2, jc) for jc in (18, 20, 24, 30)]
        + [(22, 0, 0, jc) for jc in (20, 24, 26, 28, 30, 34, 40)]
        + [(22, 1, 2, jc) for jc in (20, 24, 26, 28, 30, 34, 40)]
        + [(24, 0, 0, jc) for jc in (22, 26, 30, 36, 42)]
    )
    sub_jobs: List[Tuple[int, float, bool]] = [
        (24, 0.50, False), (24, 0.75, False), (24, 0.90, False), (24, 1.00, False),
        (24, 0.50, True), (24, 0.75, True),
    ]
    grav_jobs: List[Tuple[int, float]] = [(4, 0.01), (6, 0.03), (6, 0.01), (6, 0.003), (8, 0.01)]

    print(f"Dispatching Route 4 Wave 2: {len(spincap_jobs)} spin-cap (512-bit) + {len(sub_jobs)} d24 sublinear + {len(grav_jobs)} pure-60-digit graviton jobs...", flush=True)
    h_sc = [solve_spincap_512_task.spawn(j) for j in spincap_jobs]
    h_sub = [solve_sublinear_d24_task.spawn(j) for j in sub_jobs]
    h_gr = [run_true_finite_spincap_graviton_task.spawn(j) for j in grav_jobs]

    res_sc = [h.get() for h in h_sc]
    res_sub = [h.get() for h in h_sub]
    res_gr = [h.get() for h in h_gr]

    out = {
        "exp4a1_spincap_512bit": res_sc,
        "exp4a2_sublinear_d24_512bit": res_sub,
        "exp4a3_true_finite_spincap_60digit": res_gr,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    save_route4_w2_volume.remote(out)
    out_path = ART_DIR / "route4_wave2_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    raw_txt = out_path.read_text()
    assert "NaN" not in raw_txt and "Infinity" not in raw_txt, "NaN/Inf in route4 wave2 JSON!"

    print(f"\n=== Route 4 Wave 2 Complete ({out['elapsed_sec']:.1f}s) -> {out_path} ===", flush=True)
    for r in res_sc:
        print(f"  [SpinCap d={r['d_max']} q>={r['q_min']} Jcap={r['j_cap']:2d}] feas={r['feasible']} int={r['g10_over_g00']} terms=({r['term_lo']},{r['term_hi']})")
    for r in res_sub:
        print(f"  [Sublin d=24 sig={r['sigma']:.2f} tail={r['with_tail']}] feas={r['feasible']} int={r['g10_over_g00']}")
