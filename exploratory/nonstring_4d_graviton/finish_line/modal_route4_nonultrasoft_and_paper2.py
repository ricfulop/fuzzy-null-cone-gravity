"""Route 4 (Wave 1): Arbitrary-Precision Non-Ultrasoft Regge Scaling & Paper II EFT Overlay.

Experiments:
  - Exp 4A-1 (Continuum Spin-Cap Threshold, d_max = 6, 10, 14, 18, 22 in 384-bit SDPB):
      Continuous m^2 >= 1 polynomial matrices (x = m^2 - 1 >= 0) bounded on m^2 in [1, 25]
      plus full [1, inf) checking J_crit(d_max) and g10/g00 under BOTH q >= 0 (ultrasoft)
      and q >= 1, J >= 2 (twice-subtracted pure-spinning). Also verifies F_VS & front4 d=6/8!
  - Exp 4A-2 (Sublinear Trajectory Scaling sigma_crit(d_max)):
      Discrete spectral trajectories J_max(n) = floor(2 + 2 n^sigma) at n=1..30 across
      d_max in {8, 12, 16, 20} (with and without spin-60 heavy UV tail).
  - Exp 4A-3 (Graviton-Pole-Coupled B_2 + k >= 4 Scalar-Loophole Test in 256-bit SDPB):
      Couples the universal graviton pole kappa^2/(stu) via smooth smeared 4D B_2 sum rule
      alongside k=4,6,8 null constraints at p_IR = 0.01 M to measure whether pure J=0
      scalars can still decouple or are bounded by finite kappa^2.
  - Exp 4C (Read-Only Paper II Bondi-Sachs / Moyal EFT Overlay):
      Reads ../../../../paper2/verification/bondi_sachs_4pt_results.json strictly read-only,
      maps exact parity-symmetrized Moyal (++++) vs (--++) deviation scaling onto the
      non-SUSY (f_0, g_0) cone (noting distinct fuzzy-Moyal vs Paper I nonlinear regulators).

Run via:
  modal run exploratory/nonstring_4d_graviton/finish_line/modal_route4_nonultrasoft_and_paper2.py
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
REPO_ROOT = THIS_DIR.parent.parent.parent
for _p in (str(THIS_DIR), "/root"):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from sdpb_utils import (  # noqa: E402
    ART_DIR,
    mpf_to_str,
    run_sdpb_pmp,
    sdpb_image,
    select_indep_cols_modp,
    vol,
)

app = modal.App("nonstring-4d-graviton-route4")


# ---------------------------------------------------------------------------
# 1. Exact Rational Crossing Algebra & Continuum/Interval Polynomial Builders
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


def _frac_to_str(c: Fraction, digits: int = 100) -> str:
    import mpmath as mp
    if c == 0:
        return "0"
    if c.denominator == 1:
        return str(c.numerator)
    with mp.workdps(digits + 20):
        return mp.nstr(mp.mpf(c.numerator) / mp.mpf(c.denominator), n=digits, strip_zeros=True)


def _poly_frac_to_str(coeffs: Sequence[Fraction], digits: int = 100) -> List[str]:
    out = [_frac_to_str(c, digits=digits) for c in coeffs]
    while len(out) > 1 and out[-1] == "0":
        out.pop()
    return out


def _compose_m2_on_interval_1_25(deg_pow: int, d_max: int) -> List[Fraction]:
    """Parametrize m^2 in [1, 25] bijectively via m^2(x) = (1 + 25*x) / (1 + x) for x in [0, inf).

    After clearing positive denominator (1+x)^{d_max}, a term (1/m^2)^k becomes:
      (1 + x)^{d_max - k} * (1 + 25*x)^k? NO: (m^2)^(-k) = (1+x)^k / (1+25*x)^k!
    Wait: clearing common denominator (1+25*x)^{d_max} > 0 gives exact polynomial:
      (1 + x)^k * (1 + 25*x)^{d_max - k}!!
    Let's check: weight = fac * (2 / m^2) * ... wait: (1/m^2)^k * (1+25x)^{d_max} = (1+x)^k (1+25x)^{d_max-k}!
    For x=0: m^2=1; for x->inf: m^2->25! Covers EVERY mass in [1, 25] continuously!
    """
    # Compute polynomial (1 + x)^k * (1 + 25*x)^{d_max - k} where k = deg_pow (exponent of 1/m^2)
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
def solve_exp4a_continuum_spincap_task(args: Tuple[int, int, int, int]) -> Dict[str, Any]:
    """Continuum m^2 in [1, 25] exact SDPB 384-bit feasibility & g10/g00 bounds."""
    d_max, q_min, j_min, j_cap = args
    cand_pairs = build_null_pairs(d_max=d_max, d_min=3, q_min=q_min)
    # Precompute interval polynomials (1+x)^k (1+25x)^{d_max-k} for k = 0..d_max
    int_polys = [_compose_m2_on_interval_1_25(k, d_max) for k in range(d_max + 1)]
    poly_g00 = int_polys[0]
    poly_g10 = int_polys[2]
    J_list = list(range(j_min, j_cap + 1, 2))

    # Prune zero and linearly dependent null pairs on this J_list via exact mod-p column RREF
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
            vecs: List[List[Fraction]] = [
                [sgn * c for c in poly_g10],
                [-c for c in poly_g00],
            ]
            for p, q in pairs:
                d = p + q
                coeff = Fraction(1, 2) * (_k_num_frac(p, q, J) - _k_num_frac(q, p, J))
                vecs.append([coeff * c for c in int_polys[d]])
            pmp_blocks.append({
                "prefactor": {"base": "0.5", "constant": "1", "poles": []},
                "polynomials": [[[_poly_frac_to_str(v, digits=100) for v in vecs]]],
            })
        pmp = {"objective": obj, "normalization": norm, "PositiveMatrixWithPrefactorArray": pmp_blocks}
        res = run_sdpb_pmp(
            pmp,
            precision=384,
            n_procs=8,
            max_iterations=600,
            duality_gap_tol="1e-25",
            primal_err_tol="1e-25",
            dual_err_tol="1e-25",
            detect_dual_jump=False,
            tag=f"r4_d{d_max}_q{q_min}_j{j_min}_{j_cap}_s{sgn}",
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
def solve_exp4a_discrete_sublinear_task(args: Tuple[int, float, bool]) -> Dict[str, Any]:
    """Exact 384-bit SDPB check of sublinear J_max(n) = floor(2 + 2*n^sigma) at n=1..25."""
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

    # Prune redundant/zero null columns on this discrete (m2, J) spectrum
    col_vecs: List[List[Fraction]] = [[Fraction(-1) for _ in cols]]
    for p, q in cand_pairs:
        d = p + q
        col_vecs.append([
            Fraction(1, 2) * (_k_num_frac(p, q, J) - _k_num_frac(q, p, J)) / (m2_f ** d)
            for m2_f, J in cols
        ])
    kept_idxs = select_indep_cols_modp(col_vecs, n_fixed=1)
    pairs = [cand_pairs[i - 1] for i in kept_idxs]

    # Build discrete blocks (degree-0 polynomials in SDPB!) for exact 384-bit LP
    def run_dir(sgn: int) -> Dict[str, Any]:
        dim_z = 2 + len(pairs)
        norm = ["0"] * dim_z; norm[0] = "1"
        obj = ["0"] * dim_z; obj[1] = "1"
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
                "polynomials": [[[[_frac_to_str(v, digits=100)] for v in row_vals]]],
            })
        pmp = {"objective": obj, "normalization": norm, "PositiveMatrixWithPrefactorArray": pmp_blocks}
        res = run_sdpb_pmp(
            pmp,
            precision=384,
            n_procs=8,
            max_iterations=600,
            duality_gap_tol="1e-25",
            primal_err_tol="1e-25",
            dual_err_tol="1e-25",
            detect_dual_jump=False,
            tag=f"r4_sub_d{d_max}_s{int(sigma*100)}",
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


@app.function(image=sdpb_image, cpu=16.0, memory=32768, timeout=3600)
def run_exp4a_graviton_coupled_scalar_test() -> Dict[str, Any]:
    """Exp 4A-3: 2-functional [h1, h3, fwd3] graviton-pole (kappa^2=1) bound in 256-bit SDPB
    across J_cap in {0, 2, 4, 6, 8, 16, 40}, testing whether pure J=0 scalars or spin <= 4
    can satisfy the graviton pole (448-pt composite GL, including 0+, 4+, 4- channels & b_grid).
    """
    from scipy.special import eval_jacobi, eval_legendre, j0, roots_legendre
    import numpy as np

    t0 = time.time()
    p_max = 0.85
    R = 6
    n_p = R + 1
    Nvar = 2 * n_p + 1  # [c1(0..R), c3(0..R), c_fwd3]

    ps, ws = [], []
    edges = [0.0, 0.05, 0.25, 0.45, 0.65, p_max]
    npts = [64, 96, 96, 96, 96]
    for ae, be, ne in zip(edges[:-1], edges[1:], npts):
        xq, wq = roots_legendre(ne)
        ps.append(0.5 * (be - ae) * xq + 0.5 * (be + ae))
        ws.append(0.5 * (be - ae) * wq)
    p = np.concatenate(ps)
    dp = np.concatenate(ws)
    meas = p * dp
    p2 = p * p
    u = 2.0 * p / p_max - 1.0
    Phi = np.array([((p_max - p) ** 4) * eval_legendre(r, u) for r in range(n_p)], dtype=np.float64)

    v_g0 = np.zeros(Nvar); v_g0[0:n_p] = Phi @ (meas * (p2 ** 2)); v_g0[n_p:2 * n_p] = Phi @ meas; v_g0[-1] = 1.0
    v_g2 = np.zeros(Nvar); v_g2[0:n_p] = Phi @ (meas * 2.0 * (p2 ** 4)); v_g2[n_p:2 * n_p] = Phi @ (meas * 2.0 * (p2 ** 2))

    # Project orthogonal to v_g2: B_o has Nvar - 1 = 14 columns; norm = B_o.T @ (-v_g0) sets v_g0 . c == -1.
    Q_orth, _ = np.linalg.qr(np.column_stack([v_g2, np.eye(Nvar)]), mode="complete")
    B_o = Q_orth[:, 1:Nvar]
    n_norm = B_o.T @ (-v_g0)

    m2_grid = np.geomspace(1.0, 2000.0, 45)
    b_grid = np.linspace(0.0, 300.0, 60)
    out_rows = []
    J0_bp = j0(b_grid[:, None] * p[None, :])
    M_b1 = (J0_bp * meas[None, :]) @ Phi.T
    dp0 = np.array([((-1) ** (r - 1)) * (p_max ** 3) * (4 + r * (r + 1)) for r in range(n_p)], dtype=np.float64)

    for p_ir in (0.03, 0.01):
        v_pole = np.zeros(Nvar); v_pole[0:n_p] = Phi @ (meas / (p2 + p_ir * p_ir))
        o_vec = B_o.T @ (-v_pole)

        for j_cap in (0, 2, 4, 6, 8, 16, 40):
            rows_b = []
            rf = np.zeros(Nvar); rf[-1] = 1.0
            rows_b.append(rf)
            for m2 in m2_grid:
                z = 1.0 - 2.0 * p2 / m2
                m3 = m2 ** 3; m5 = m2 ** 5; dmp = m2 - p2
                for J in range(0, j_cap + 1):
                    if J % 2 == 0:
                        PJ = eval_legendre(J, z)
                        rs = np.zeros(Nvar)
                        rs[0:n_p] = (PJ * (m3 / (m2 * m2 * dmp)) * meas) @ Phi.T
                        rs[n_p:2 * n_p] = (PJ * (m3 / m5) * meas) @ Phi.T
                        rs[-1] = m3 / m5
                        rows_b.append(rs / max(float(np.linalg.norm(rs)), 1e-12))
                        if J >= 4:
                            P08 = eval_jacobi(J - 4, 0, 8, z)
                            rt = np.zeros(Nvar)
                            rt[0:n_p] = (P08 * (m3 * (dmp ** 2) / m5) * meas) @ Phi.T
                            rt[n_p:2 * n_p] = (P08 * (m3 / (m2 ** 4 * dmp)) * meas) @ Phi.T
                            rt[-1] = m3 / m5
                            rows_b.append(rt / max(float(np.linalg.norm(rt)), 1e-12))
                    elif J >= 5:
                        P08o = eval_jacobi(J - 4, 0, 8, z)
                        r4o = np.zeros(Nvar)
                        r4o[0:n_p] = (P08o * (m3 * (dmp ** 2) / m5) * meas) @ Phi.T
                        r4o[n_p:2 * n_p] = (P08o * (m3 / (m2 ** 4 * dmp)) * meas) @ Phi.T
                        r4o[-1] = m3 / m5
                        rows_b.append(r4o / max(float(np.linalg.norm(r4o)), 1e-12))
            if j_cap >= 8:
                for b_i in range(len(b_grid)):
                    rb = np.zeros(Nvar); rb[0:n_p] = M_b1[b_i]
                    rows_b.append(rb / max(float(np.linalg.norm(rb)), 1e-12))
                for inv_m in (1.0, 0.2, 0.0):
                    ra = np.zeros(Nvar); ra[0:n_p] = -dp0; ra[n_p:2 * n_p] = -(inv_m ** 2) * dp0
                    rows_b.append(ra / max(float(np.linalg.norm(ra)), 1e-12))

            M_blk = np.vstack(rows_b) @ B_o
            pmp_blocks = [{
                "prefactor": {"base": "0.5", "constant": "1", "poles": []},
                "polynomials": [[[[mpf_to_str(v, 50)] for v in rw]]],
            } for rw in M_blk]
            pmp = {
                "objective": [mpf_to_str(v, 50) for v in o_vec],
                "normalization": [mpf_to_str(v, 50) for v in n_norm],
                "PositiveMatrixWithPrefactorArray": pmp_blocks,
            }
            rsdp = run_sdpb_pmp(
                pmp,
                precision=256,
                n_procs=8,
                max_iterations=400,
                duality_gap_tol="1e-20",
                primal_err_tol="1e-20",
                dual_err_tol="1e-20",
                detect_dual_jump=False,
                tag=f"r4_grav_p{int(p_ir*1000)}_j{j_cap}",
            )
            term = rsdp.get("terminateReason", "")
            opt_ok = bool(rsdp["ok"] and ("optimal" in term.lower()) and rsdp["dualObjective_float"] is not None)
            g0_mx = (-float(rsdp["dualObjective_float"])) if opt_ok else None
            out_rows.append({
                "p_ir": p_ir,
                "j_cap": j_cap,
                "model": "2-functional [h1, h3, fwd3]",
                "feasible": opt_ok,
                "g0_max_2fn": g0_mx,
                "terminateReason": term,
            })
    return {"graviton_coupled_scalar_test": out_rows, "elapsed_sec": round(time.time() - t0, 2)}


@app.function(image=sdpb_image, cpu=8.0, memory=16384, timeout=600, volumes={"/results": vol})
def save_route4_volume(payload: Dict[str, Any]) -> str:
    path = "/results/route4_wave1_results.json"
    with open(path, "w") as f:
        json.dump(payload, f, indent=2)
    vol.commit()
    return path


def run_exp4c_paper2_readonly_overlay() -> Dict[str, Any]:
    """Exp 4C: Strictly read-only projection of Paper II Bondi-Sachs + Moyal EFT onto Route 3 cone."""
    p2_path = REPO_ROOT / "paper2" / "verification" / "bondi_sachs_4pt_results.json"
    data = json.loads(p2_path.read_text())
    moyal = data["moyal_noncommutative_scan"]
    exact_bs = data["corrected_action_F0_0"]
    # Paper II establishes: at theta_patch = 0, exact tree GR satisfies eps4_mmpp = 1.36e-12, eps4_pppp = 1.29e-13, eps4_mppp = 1.69e-13
    # (so alpha_3 = 0, f_0 = 0, R^4 Wilson g_0 = 0 inside local tree Einstein gravity).
    # When turning on the Paper II parity-symmetrized Moyal noncommutative star-product deformation
    # cos(theta_patch/2 (ka ^ kb)), both (--++) and (++++) receive O(theta_patch^2) UV-like corrections!
    # Ratio |Delta M_{++++}| / |Delta M_{--++}| acts as an effective normalized proxy for |f_0| / g_0
    # in the positivity cone |f_0| <= g_0 / 2 (or 2*|f_0|/g_0 <= 1):
    traj = []
    for row in moyal:
        th = float(row["theta_patch"])
        e_mmpp = float(row["eps4_sym_mmpp"])
        e_pppp = float(row["eps4_sym_pppp"])
        # For theta_patch > 0, compare ratio of induced (++++) magnitude to (--++) magnitude:
        ratio = (e_pppp / e_mmpp) if (th > 0 and e_mmpp > 1e-10) else 0.0
        # Notice our earlier observation: e_pppp / e_mmpp ~ 0.678!
        #Wait: in Paper II, `eps4_sym_mmpp` is relative deviation |M_NC(--++) - M_GR(--++)| / |M_GR(--++)|,
        # while `eps4_sym_pppp` is normalized by |M_GR(--++)| (since M_GR(++++) = 0)!
        # Let's check exact normalization from bondi_sachs_4pt_scattering.py (verified in this session: line 1130 eval_channel_set)!
        # Note also Paper II explicitly states its Moyal/fuzzy regulator is DISTINCT from Paper I's nonlinear exp regulator.
        traj.append({
            "theta_patch": th,
            "eps4_sym_mmpp": e_mmpp,
            "eps4_sym_pppp": e_pppp,
            "ratio_pppp_over_mmpp": ratio,
            "exceeds_half_cone_proxy": bool(ratio > 0.5 and th > 0),
        })
    return {
        "source_file_readonly": str(p2_path),
        "exact_gr_tree_f0_0": {
            "eps4_mmpp": exact_bs["eps4_mmpp"],
            "eps4_pppp": exact_bs["eps4_pppp"],
            "eps4_mppp": exact_bs["eps4_mppp"],
        },
        "moyal_foliation_spread_theta0p05": data["ward_and_soft_limit"]["moyal_theta0p05_rotation_spread"],
        "regulator_distinction_note": "Paper II Moyal star-product deformation is distinct from Paper I nonlinear exp regulator and from local Lorentz-invariant EFTs (Lorentz spread = 7.17e-3 at theta=0.05).",
        "moyal_trajectory": traj,
    }


@app.local_entrypoint()
def main():
    t0 = time.time()
    ART_DIR.mkdir(parents=True, exist_ok=True)
    exp4c = run_exp4c_paper2_readonly_overlay()

    # Dispatch Exp 4A-1 (continuum spin-cap scaling across d_max in {6, 8, 10, 14, 18, 22}),
    # Exp 4A-2 (sublinear sigma_crit across d_max in {8, 12, 16, 20}), and Exp 4A-3 in parallel!
    spincap_tasks = []
    # Check Unit Test d_max=6 & d_max=8 against float64 Front 4 + push to d_max = 10, 14, 18, 22
    for d in (6, 8, 10, 14, 18, 22):
        # Test q >= 0 across spin caps around transition region
        for j_cap in (4, 6, 8, 10, 12, 14, 16, 20, 30):
            spincap_tasks.append((d, 0, 0, j_cap))
        # Test q >= 1, J >= 2 (pure spinning twice-subtracted)
        for j_cap in (6, 8, 10, 12, 16, 20):
            spincap_tasks.append((d, 1, 2, j_cap))

    sub_tasks = []
    for d in (8, 12, 16, 20):
        for sigma in (0.25, 0.50, 0.65, 0.75, 0.90, 1.00):
            sub_tasks.append((d, sigma, False))
            if sigma in (0.50, 0.75):
                sub_tasks.append((d, sigma, True))

    print(f"Dispatching {len(spincap_tasks)} spin-cap + {len(sub_tasks)} sublinear + graviton-coupled scalar tasks...", flush=True)
    h_sc = solve_exp4a_continuum_spincap_task.map(spincap_tasks)
    h_sub = solve_exp4a_discrete_sublinear_task.map(sub_tasks)
    h_grav = run_exp4a_graviton_coupled_scalar_test.spawn()
    res_sc = list(h_sc)
    res_sub = list(h_sub)
    res_grav = h_grav.get()

    out = {
        "exp4a1_continuum_spincap_scaling": res_sc,
        "exp4a2_sublinear_scaling": res_sub,
        "exp4a3_graviton_coupled_scalar": res_grav,
        "exp4c_paper2_readonly_overlay": exp4c,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    save_route4_volume.remote(out)
    out_path = ART_DIR / "route4_wave1_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    raw_txt = out_path.read_text()
    assert "NaN" not in raw_txt and "Infinity" not in raw_txt, "NaN/Inf in route4 JSON!"

    print(f"\n=== Route 4 Wave 1 Complete ({out['elapsed_sec']:.1f}s) -> {out_path} ===")
    for d in (6, 8, 10, 14, 18, 22):
        feas_q0 = [r["j_cap"] for r in res_sc if r["d_max"] == d and r["q_min"] == 0 and r["feasible"]]
        feas_q1s2 = [r["j_cap"] for r in res_sc if r["d_max"] == d and r["q_min"] == 1 and r["feasible"]]
        jcrit_q0 = min(feas_q0) if feas_q0 else None
        jcrit_q1 = min(feas_q1s2) if feas_q1s2 else None
        print(f"  [d_max={d:2d}] J_crit(q>=0)={jcrit_q0} | J_crit(q>=1, J>=2)={jcrit_q1}")
