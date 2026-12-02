#!/usr/bin/env python3
"""Wave 13 cross-family adversarial audit probes for Wave 12 Pillar 3
(finite-N matrix chaos, Benettin Lyapunov spectra, fuzzy-sphere scars, KMS SDP bands, Lean, tests).

Usage
-----
    python3 probes_pillar3.py            # full run  (~15-20 min wall: 2 worker processes x 2 BLAS threads)
    python3 probes_pillar3.py --quick    # reduced run (< 3 min wall)

Outputs (written ONLY next to this file):
    probe_results_pillar3.json        (full mode)
    probe_results_pillar3_quick.json  (--quick mode)

The original Wave 12 modules are imported for their functions only.  None of their
`run_module3*` drivers, `save_json_strict`, or `append_decision` helpers is called, so no
committed Wave 12 artifact can be overwritten.  Every probe is a function `probe_<name>(quick)`
returning a JSON-serialisable dict.
"""

from __future__ import annotations

import argparse
import datetime as _dt
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

for _k, _v in (("OMP_NUM_THREADS", "2"), ("OPENBLAS_NUM_THREADS", "2"), ("MKL_NUM_THREADS", "2"),
               ("TORCH_NUM_THREADS", "4"), ("ELAN_OFFLINE", "1"), ("PYTHONDONTWRITEBYTECODE", "1")):
    os.environ.setdefault(_k, _v)
sys.dont_write_bytecode = True

import numpy as np
import scipy.linalg as la

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
P3 = REPO / "exploratory" / "wave12_pillar3_matrix_chaos_and_eth"
BMN3 = REPO / "exploratory" / "bmn_3mat_kms_bootstrap"
AUDIT_PREFIX = "exploratory/wave13_cross_family_audit/pillar3/"
for _p in (str(P3), str(BMN3)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import module3a_gauged_singlet_chaos_sff_otoc as m3a  # noqa: E402
import module3b_sun_benettin_lyapunov_mps as m3b  # noqa: E402
import module3c_eth_fuzzy_scars_vs_kms_sdp as m3c  # noqa: E402
import module3d_scar_convergence_and_myers_transition as m3d  # noqa: E402
from su2_3mat_ed import SU2ThreeMatrixED  # noqa: E402

LEAN_BIN_DEFAULT = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"

# Original module3d fine-grid sweep specification (copied verbatim, module3d:370-379)
SWEEP_SPECS = [
    ("N4_eps0.25", 4, 0.25, [0.6, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.5], 32, 18.0, 4.5),
    ("N4_eps0.50", 4, 0.50, [0.7, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.6], 32, 18.0, 4.5),
    ("N4_eps1.00", 4, 1.00, [0.8, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.7], 32, 18.0, 4.5),
    ("N6_eps0.25", 6, 0.25, [0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2], 32, 16.0, 4.0),
    ("N6_eps0.50", 6, 0.50, [0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2], 32, 16.0, 4.0),
    ("N6_eps1.00", 6, 1.00, [0.5, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.4], 32, 16.0, 4.0),
    ("N8_eps0.50", 8, 0.50, [0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2], 10, 16.0, 4.0),
    ("N12_eps0.50", 12, 0.50, [0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0], 6, 14.0, 4.0),
]
SPEC = {s[0]: s for s in SWEEP_SPECS}
SADDLE_XC = 128.0 ** 0.25


# ---------------------------------------------------------------------------
# Generic helpers
# ---------------------------------------------------------------------------

def utc_now() -> str:
    return _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def jsonable(obj: Any, path: str = "root", nonfinite: Optional[List[str]] = None) -> Any:
    """Recursively convert numpy types.  Non-finite floats raise, unless a `nonfinite` list is
    given, in which case they become null and their paths are recorded (output stays NaN-free)."""
    if isinstance(obj, dict):
        return {str(k): jsonable(v, f"{path}.{k}", nonfinite) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [jsonable(v, f"{path}[{i}]", nonfinite) for i, v in enumerate(obj)]
    if isinstance(obj, np.ndarray):
        return jsonable(obj.tolist(), path, nonfinite)
    if isinstance(obj, (bool, np.bool_)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        v = float(obj)
        if not math.isfinite(v):
            if nonfinite is None:
                raise ValueError(f"non-finite float at {path}: {v}")
            nonfinite.append(path)
            return None
        return v
    if obj is None or isinstance(obj, (int, str)):
        return obj
    return str(obj)


def load_committed(name: str) -> Dict:
    return json.loads((P3 / name).read_text(encoding="utf-8"))


def git_status_lines() -> List[str]:
    try:
        out = subprocess.check_output(["git", "-C", str(REPO), "status", "--porcelain"], text=True)
    except Exception as exc:  # pragma: no cover
        return [f"git-error: {exc}"]
    return [ln for ln in out.splitlines() if ln.strip()]


def outside_audit(lines: Sequence[str]) -> List[str]:
    bad = []
    for ln in lines:
        path = ln[3:].strip().strip('"')
        if path.startswith("exploratory/wave13_cross_family_audit/"):
            continue  # this auditor or a parallel auditor's sandbox
        bad.append(ln)
    return bad


def r2_fuzzy(N: int, mu: float) -> float:
    """Classical BPS fuzzy-sphere R^2 = c^2 N (N^2-1)/4 with c = mu/g, g = 1/sqrt(N)."""
    return (mu * mu * N) * N * (N * N - 1.0) / 4.0


def x_c(mu_c: float, N: int, eps: float) -> float:
    return mu_c * ((N * N - 1.0) ** 0.25) / (eps ** 0.25)


def mu_c_midpoint(mus: Sequence[float], vals: Sequence[float]) -> float:
    rows = [{"mu": float(m), "lambda_max": float(v), "h_KS_per_N2": float(v)} for m, v in zip(mus, vals)]
    return float(m3d._pinpoint_cliff(rows)["mu_c_midpoint"])


def default_dt(N: int, mu: float) -> float:
    return min(0.004, 0.004 / max(1.0, mu * ((N / 4.0) ** 0.75)))


def traj(N: int, eps: float, mu: float, K: int, T_tot: float, T_warm: float, *, dt: Optional[float] = None,
         seed: Optional[int] = None, qr_every: int = 25, fuzzy: bool = True, alpha_fac: float = 1.0) -> Dict:
    g = 1.0 / math.sqrt(N)
    dt = default_dt(N, mu) if dt is None else dt
    seed = 70 + int(round(100.0 * mu)) if seed is None else seed
    return m3b.run_benettin_trajectory(N=N, d=3, mu=mu, g=g, alpha=alpha_fac * g * mu, E_target=eps * N * N,
                                       K_tan=K, T_tot=T_tot, T_warm=T_warm, dt=dt, qr_every=qr_every,
                                       fuzzy_init=fuzzy, seed=seed)


def lin_slope_se(x: Sequence[float], y: Sequence[float]) -> Tuple[float, float]:
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    A = np.vstack([x, np.ones_like(x)]).T
    coef, res, _, _ = np.linalg.lstsq(A, y, rcond=None)
    n = len(x)
    if n <= 2:
        return float(coef[0]), 0.0
    resid = y - A @ coef
    s2 = float(resid @ resid) / (n - 2)
    se = math.sqrt(s2 / float(np.sum((x - x.mean()) ** 2)))
    return float(coef[0]), se


def welch_t(a: Sequence[float], b: Sequence[float]) -> float:
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    if len(a) < 2 or len(b) < 2:
        return 0.0
    den = math.sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b))
    return float((b.mean() - a.mean()) / den) if den > 0 else 0.0


def even_parity_indices(ed: SU2ThreeMatrixED, N_cut: int) -> List[int]:
    rows_k = ed.harm_by_J[0]
    states = [(k, n) for k in rows_k if k <= N_cut for n in range((N_cut - k) // 2 + 1)]
    return [i for i, (k, n) in enumerate(states) if k % 2 == 0]


def r_values(levels: np.ndarray) -> np.ndarray:
    s = np.diff(np.asarray(levels, float))
    return np.minimum(s[:-1], s[1:]) / np.maximum(np.maximum(s[:-1], s[1:]), 1e-15)


def block_bootstrap_se(x: np.ndarray, block: int = 10, n_boot: int = 2000, seed: int = 0) -> float:
    rng = np.random.default_rng(seed)
    nb = len(x) // block
    if nb < 2:
        return float(np.std(x) / math.sqrt(max(len(x), 1)))
    blocks = x[: nb * block].reshape(nb, block).mean(axis=1)
    idx = rng.integers(0, nb, size=(n_boot, nb))
    return float(np.std(blocks[idx].mean(axis=1)))


# ---------------------------------------------------------------------------
# Probe 1: K_tan partial-sum bias of h_KS and whether x_c depends on it
# ---------------------------------------------------------------------------

def _spectrum_summary(name: str, N: int, eps: float, mu: float, K: int, T: float, W: float) -> Dict:
    t0 = time.time()
    r = traj(N, eps, mu, K, T, W)
    ex = np.asarray(r["spectrum"], float)
    n_phys = 2 * (N * N - 1) - 3  # code's own max_phys_pos for d=3 (module3b:290)

    def top(k: int) -> float:
        return float(np.sum(np.clip(ex[:k], 0.0, None)) / (N * N))

    h_phys = top(n_phys)
    return {
        "case": name, "N": N, "eps": eps, "mu": mu, "K_run": int(r["K_tan"]),
        "tangent_space_dim": 2 * 3 * (N * N - 1), "n_phys_positive_bound_code": n_phys,
        "n_positive_finite_time": int(np.sum(ex > 0.0)),
        "lambda_max": float(ex[0]), "mean_R2": float(r["mean_R2"]), "R2_fuzzy_cl": r2_fuzzy(N, mu),
        "h_top6_per_N2": top(6), "h_top10_per_N2": top(10), "h_top32_per_N2": top(32),
        "h_top_nphys_per_N2": h_phys, "h_all_positive_per_N2": top(len(ex)),
        "frac_top6_of_nphys": top(6) / h_phys, "frac_top10_of_nphys": top(10) / h_phys,
        "frac_top32_of_nphys": top(32) / h_phys,
        "frac_top32_of_all_positive": top(32) / max(top(len(ex)), 1e-30),
        "exps_head": ex[:12].tolist(),
        "exps_around_nphys": ex[max(0, n_phys - 4): n_phys + 12].tolist(),
        "spectrum_norm_shape": (ex[:n_phys] / ex[0]).tolist(),
        "max_rel_dE": float(r["max_rel_dE"]), "max_G_norm": float(r["max_G_norm"]),
        "wall_sec": time.time() - t0,
    }


def _extrapolate_fraction(shape: Sequence[float], n_target: int, k: int) -> float:
    s = np.clip(np.asarray(shape, float), 0.0, None)
    xs = (np.arange(len(s)) + 0.5) / len(s)
    xt = (np.arange(n_target) + 0.5) / n_target
    st = np.interp(xt, xs, s)
    return float(np.sum(st[:k]) / np.sum(st))


def probe_ktan_bias(quick: bool) -> Dict:
    m3d_json = load_committed("module3d_results.json")
    out: Dict[str, Any] = {}

    # (a) Full / near-full spectra
    cases = [("N4_eps0.50_mu0.70_escaped", 4, 0.5, 0.7, 90, 18.0, 4.5),
             ("N4_eps0.50_mu1.40_trapped", 4, 0.5, 1.4, 90, 18.0, 4.5),
             ("N6_eps0.50_mu0.50_escaped", 6, 0.5, 0.5, 70 if quick else 105, 16.0, 4.0)]
    if not quick:
        cases.append(("N8_eps0.50_mu0.50_escaped", 8, 0.5, 0.5, 128, 16.0, 4.0))
    spectra = [_spectrum_summary(*c) for c in cases]
    out["spectra"] = spectra

    shape_src = spectra[-1]
    n12 = 2 * (12 * 12 - 1) - 3
    n8 = 2 * (8 * 8 - 1) - 3
    out["extrapolated_capture_fraction"] = {
        "shape_source_case": shape_src["case"],
        "N8_top10_of_nphys": (_extrapolate_fraction(shape_src["spectrum_norm_shape"], n8, 10)
                              if shape_src["N"] != 8 else shape_src["frac_top10_of_nphys"]),
        "N12_top6_of_nphys": _extrapolate_fraction(shape_src["spectrum_norm_shape"], n12, 6),
        "N6_top32_of_nphys_measured": next(s["frac_top32_of_nphys"] for s in spectra if s["N"] == 6),
    }

    # (b) Committed JSON: does x_c depend on h_KS at all?  Compare lambda-based and h-based mu_c.
    per_curve = {}
    for key, blk in m3d_json["myers_fine_cliff"].items():
        N, eps = blk["N"], blk["eps"]
        mus = [r["mu"] for r in blk["rows"]]
        lam = [r["lambda_max"] for r in blk["rows"]]
        hks = [r["h_KS_per_N2"] for r in blk["rows"]]
        mc_l = mu_c_midpoint(mus, lam)
        mc_h = mu_c_midpoint(mus, hks)
        per_curve[key] = {
            "N": N, "eps": eps, "K_tan": blk["rows"][0]["K_tan"],
            "mu_c_lambda_recomputed": mc_l, "mu_c_lambda_committed": blk["cliff"]["mu_c_midpoint"],
            "x_c_lambda": x_c(mc_l, N, eps), "mu_c_hKS": mc_h, "x_c_hKS": x_c(mc_h, N, eps),
            "lambda_drop_ratio": blk["cliff"]["lambda_pre_cliff"] / blk["cliff"]["lambda_post_cliff"],
            "hKS_drop_ratio": blk["cliff"]["hks_pre_cliff"] / blk["cliff"]["hks_post_cliff"],
            "escaped_flags": [bool(r["mean_R2"] < 0.5 * r2_fuzzy(N, r["mu"])) for r in blk["rows"]],
            "mean_R2_over_R2fuzzy": [r["mean_R2"] / r2_fuzzy(N, r["mu"]) for r in blk["rows"]],
        }
    out["committed_curves"] = per_curve
    eps_l = [0.25, 0.5, 1.0]

    def beta(Nn: int, which: str) -> float:
        return float(np.polyfit(np.log(eps_l), np.log([per_curve[f"N{Nn}_eps{e:.2f}"][which] for e in eps_l]), 1)[0])

    Nl = [4, 6, 8, 12]
    out["fits_from_committed_json"] = {
        "beta_eps_N4_lambda": beta(4, "mu_c_lambda_recomputed"), "beta_eps_N6_lambda": beta(6, "mu_c_lambda_recomputed"),
        "beta_eps_N4_hKS": beta(4, "mu_c_hKS"), "beta_eps_N6_hKS": beta(6, "mu_c_hKS"),
        "gamma_N_lambda": float(np.polyfit(np.log(Nl), np.log([per_curve[f"N{n}_eps0.50"]["mu_c_lambda_recomputed"] for n in Nl]), 1)[0]),
        "gamma_N_hKS": float(np.polyfit(np.log(Nl), np.log([per_curve[f"N{n}_eps0.50"]["mu_c_hKS"] for n in Nl]), 1)[0]),
        "gamma_N_exact_for_(N^2-1)^(-1/4)": float(np.polyfit(np.log(Nl), np.log([(n * n - 1.0) ** -0.25 for n in Nl]), 1)[0]),
        "x_c_lambda_range": [min(v["x_c_lambda"] for v in per_curve.values()), max(v["x_c_lambda"] for v in per_curve.values())],
        "x_c_hKS_range": [min(v["x_c_hKS"] for v in per_curve.values()), max(v["x_c_hKS"] for v in per_curve.values())],
        "lambda_drop_range": [min(v["lambda_drop_ratio"] for v in per_curve.values()), max(v["lambda_drop_ratio"] for v in per_curve.values())],
        "hKS_drop_range": [min(v["hKS_drop_ratio"] for v in per_curve.values()), max(v["hKS_drop_ratio"] for v in per_curve.values())],
    }

    # (c) Full mode: rerun the three N = 4 sweeps with K = 32 (reproduction) and redo the
    #     cliff analysis with top-6 / top-10 / top-32 partial KS sums.
    if not quick:
        redo = {}
        for key in ("N4_eps0.25", "N4_eps0.50", "N4_eps1.00"):
            _, N, eps, grid, K, T, W = SPEC[key]
            lam, h6, h10, h32, dlam, dh = [], [], [], [], [], []
            committed_rows = m3d_json["myers_fine_cliff"][key]["rows"]
            for mu, cr in zip(grid, committed_rows):
                r = traj(N, eps, mu, K, T, W)
                ex = np.clip(np.asarray(r["spectrum"], float), 0.0, None)
                lam.append(float(r["lambda_max"]))
                h6.append(float(ex[:6].sum() / (N * N)))
                h10.append(float(ex[:10].sum() / (N * N)))
                h32.append(float(ex[:32].sum() / (N * N)))
                dlam.append(abs(r["lambda_max"] - cr["lambda_max"]))
                dh.append(abs(r["h_KS_per_N2"] - cr["h_KS_per_N2"]))
            curves = {"lambda": lam, "h_top6": h6, "h_top10": h10, "h_top32": h32}
            redo[key] = {
                "max_abs_diff_lambda_vs_committed": max(dlam), "max_abs_diff_hKS_vs_committed": max(dh),
                "curves": curves,
                "mu_c": {k: mu_c_midpoint(grid, v) for k, v in curves.items()},
                "x_c": {k: x_c(mu_c_midpoint(grid, v), N, eps) for k, v in curves.items()},
                "pre_cliff_first_point": {k: v[0] for k, v in curves.items()},
                "drop_first_over_last": {k: v[0] / v[-1] for k, v in curves.items()},
            }
        betas = {}
        for k in ("lambda", "h_top6", "h_top10", "h_top32"):
            betas[k] = float(np.polyfit(np.log(eps_l), np.log([redo[f"N4_eps{e:.2f}"]["mu_c"][k] for e in eps_l]), 1)[0])
        out["N4_rerun_partial_sum_cliffs"] = redo
        out["N4_beta_eps_by_curve"] = betas
    return out


# ---------------------------------------------------------------------------
# Probe 2: Myers-cliff sensitivity to trajectory seed and integration time
# ---------------------------------------------------------------------------

def probe_cliff_seed_and_time(quick: bool) -> Dict:
    m3d_json = load_committed("module3d_results.json")
    keys = ["N4_eps0.50"] if quick else ["N4_eps0.25", "N4_eps0.50", "N4_eps1.00", "N6_eps0.50", "N8_eps0.50", "N12_eps0.50"]
    seeds = [0, 1] if quick else [0, 1, 2]
    res: Dict[str, Any] = {"seed_rule": "seed = 70 + round(100 mu) + 1000 s (s = 0 is the committed initial condition)",
                           "K_tan": 1, "curves": {}}
    for key in keys:
        _, N, eps, grid, _, T_base, W = SPEC[key]
        committed_flags = [bool(r["mean_R2"] < 0.5 * r2_fuzzy(N, r["mu"])) for r in m3d_json["myers_fine_cliff"][key]["rows"]]
        per = {}
        for T_tot in (T_base, 2.0 * T_base):
            for s in seeds:
                lam, frac, esc = [], [], []
                for mu in grid:
                    r = traj(N, eps, mu, 1, T_tot, W, seed=70 + int(round(100.0 * mu)) + 1000 * s)
                    lam.append(float(r["lambda_max"]))
                    fr = float(r["mean_R2"]) / r2_fuzzy(N, mu)
                    frac.append(fr)
                    esc.append(bool(fr < 0.5))
                mc = mu_c_midpoint(grid, lam)
                per[f"T{T_tot:g}_s{s}"] = {"T_tot": T_tot, "seed_offset": s, "lambda": lam, "R2_over_fuzzy": frac,
                                           "escaped": esc, "mu_c": mc, "x_c": x_c(mc, N, eps)}
        summ = {}
        for T_tot in (T_base, 2.0 * T_base):
            xs = [per[f"T{T_tot:g}_s{s}"]["x_c"] for s in seeds]
            p_esc = np.mean([per[f"T{T_tot:g}_s{s}"]["escaped"] for s in seeds], axis=0)
            summ[f"T{T_tot:g}"] = {"x_c_per_seed": xs, "x_c_mean": float(np.mean(xs)),
                                   "x_c_sd": float(np.std(xs, ddof=1)) if len(xs) > 1 else 0.0,
                                   "x_c_min": float(min(xs)), "x_c_max": float(max(xs)),
                                   "P_escape_vs_mu": p_esc.tolist()}
        res["curves"][key] = {
            "N": N, "eps": eps, "mu_grid": grid, "T_base": T_base,
            "committed_escaped_flags": committed_flags,
            "seed0_Tbase_flags_match_committed": per[f"T{T_base:g}_s0"]["escaped"] == committed_flags,
            "committed_x_c": x_c(m3d_json["myers_fine_cliff"][key]["cliff"]["mu_c_midpoint"], N, eps),
            "runs": per, "summary": summ,
            "x_c_mean_shift_when_T_doubled": summ[f"T{2.0 * T_base:g}"]["x_c_mean"] - summ[f"T{T_base:g}"]["x_c_mean"],
        }
    # Aggregate statistics
    all_xc_base = [v for c in res["curves"].values() for v in c["summary"][f"T{c['T_base']:g}"]["x_c_per_seed"]]
    all_xc_2T = [v for c in res["curves"].values() for v in c["summary"][f"T{2.0 * c['T_base']:g}"]["x_c_per_seed"]]
    res["aggregate"] = {"x_c_range_Tbase_all_seeds": [min(all_xc_base), max(all_xc_base)],
                        "x_c_range_2T_all_seeds": [min(all_xc_2T), max(all_xc_2T)],
                        "claimed_collapse_range": [2.592, 2.955], "saddle_bound": SADDLE_XC,
                        "n_curve_seed_x_c_outside_claimed_range_Tbase": int(sum(1 for v in all_xc_base if not 2.592 <= v <= 2.955)),
                        "n_curve_seed_x_c_outside_claimed_range_2T": int(sum(1 for v in all_xc_2T if not 2.592 <= v <= 2.955)),
                        "n_values": len(all_xc_base)}
    if not quick:
        eps_l = [0.25, 0.5, 1.0]
        fits = {}
        for tag, mult in (("Tbase", 1.0), ("2T", 2.0)):
            betas, gammas = [], []
            for s in seeds:
                muc4 = [res["curves"][f"N4_eps{e:.2f}"]["runs"][f"T{mult * SPEC[f'N4_eps{e:.2f}'][5]:g}_s{s}"]["mu_c"] for e in eps_l]
                betas.append(float(np.polyfit(np.log(eps_l), np.log(muc4), 1)[0]))
                Nl = [4, 6, 8, 12]
                mucN = [res["curves"][f"N{n}_eps0.50"]["runs"][f"T{mult * SPEC[f'N{n}_eps0.50'][5]:g}_s{s}"]["mu_c"] for n in Nl]
                gammas.append(float(np.polyfit(np.log(Nl), np.log(mucN), 1)[0]))
            fits[tag] = {"beta_eps_N4_per_seed": betas, "beta_eps_N4_mean": float(np.mean(betas)),
                         "beta_eps_N4_sd": float(np.std(betas, ddof=1)),
                         "gamma_N_per_seed": gammas, "gamma_N_mean": float(np.mean(gammas)),
                         "gamma_N_sd": float(np.std(gammas, ddof=1))}
        res["fits_by_seed"] = fits
    return res


# ---------------------------------------------------------------------------
# Probe 3: Benettin convergence, seed spread, monotonicity significance, GAHS
# ---------------------------------------------------------------------------

def _conv_row(tag: str, r: Dict, N: int) -> Dict:
    return {"variant": tag, "lambda_max": float(r["lambda_max"]), "h_KS_per_N2_top32": float(r["h_KS_per_N2"]),
            "max_rel_dE": float(r["max_rel_dE"]), "max_G_norm": float(r["max_G_norm"]),
            "R2_over_fuzzy": float(r["mean_R2"]) / r2_fuzzy(N, float(r["mu"]))}


def probe_benettin_convergence(quick: bool) -> Dict:
    out: Dict[str, Any] = {}
    m3b_json = load_committed("module3b_results.json")
    m3d_json = load_committed("module3d_results.json")

    # (a) numerical-parameter variants at a committed escaped grid point
    cases = [("N4_eps0.50_mu0.70", 4, 0.5, 0.7, 18.0, 4.5)]
    if not quick:
        cases.append(("N6_eps0.50_mu0.50", 6, 0.5, 0.5, 16.0, 4.0))
    for name, N, eps, mu, T, W in cases:
        rows = []
        base_seed = 70 + int(round(100 * mu))
        rows.append(_conv_row("base(committed)", traj(N, eps, mu, 32, T, W), N))
        rows.append(_conv_row("T_tot x2", traj(N, eps, mu, 32, 2 * T, W), N))
        rows.append(_conv_row("dt / 2", traj(N, eps, mu, 32, T, W, dt=default_dt(N, mu) / 2), N))
        if not quick and N == 4:
            rows.append(_conv_row("qr_every 10", traj(N, eps, mu, 32, T, W, qr_every=10), N))
            rows.append(_conv_row("qr_every 50", traj(N, eps, mu, 32, T, W, qr_every=50), N))
            rows.append(_conv_row("T_warm x2 (same accumulation)", traj(N, eps, mu, 32, T + W, 2 * W), N))
        seed_rows = []
        for s in ((1, 2) if quick else ((1, 2, 3, 4) if N == 4 else (1, 2, 3))):
            seed_rows.append(_conv_row(f"seed+{1000 * s}", traj(N, eps, mu, 32, T, W, seed=base_seed + 1000 * s), N))
        esc = [r for r in seed_rows + rows[:1] if r["R2_over_fuzzy"] < 0.5]
        lam_s = [r["lambda_max"] for r in esc]
        h_s = [r["h_KS_per_N2_top32"] for r in esc]
        out[name] = {"variants": rows, "seed_rows": seed_rows,
                     "escaped_seed_lambda_mean": float(np.mean(lam_s)), "escaped_seed_lambda_sd": float(np.std(lam_s, ddof=1)) if len(lam_s) > 1 else 0.0,
                     "escaped_seed_hKS_mean": float(np.mean(h_s)), "escaped_seed_hKS_sd": float(np.std(h_s, ddof=1)) if len(h_s) > 1 else 0.0,
                     "max_rel_change_lambda_vs_base": max(abs(r["lambda_max"] / rows[0]["lambda_max"] - 1) for r in rows[1:]),
                     "max_rel_change_hKS_vs_base": max(abs(r["h_KS_per_N2_top32"] / rows[0]["h_KS_per_N2_top32"] - 1) for r in rows[1:])}

    # (b) monotonic-in-eps claim from committed JSON: first-grid points vs pooled escaped points
    mono = {}
    for N in (4, 6):
        firsts, pooled = {}, {}
        for e in (0.25, 0.5, 1.0):
            rows = m3d_json["myers_fine_cliff"][f"N{N}_eps{e:.2f}"]["rows"]
            firsts[str(e)] = {"mu": rows[0]["mu"], "hKS": rows[0]["h_KS_per_N2"], "lambda": rows[0]["lambda_max"]}
            escp = [r for r in rows if r["mean_R2"] < 0.5 * r2_fuzzy(N, r["mu"])]
            pooled[str(e)] = {"n": len(escp), "mus": [r["mu"] for r in escp],
                              "hKS": [r["h_KS_per_N2"] for r in escp], "lambda": [r["lambda_max"] for r in escp],
                              "hKS_mean": float(np.mean([r["h_KS_per_N2"] for r in escp])),
                              "hKS_sd": float(np.std([r["h_KS_per_N2"] for r in escp], ddof=1)),
                              "lambda_mean": float(np.mean([r["lambda_max"] for r in escp])),
                              "lambda_sd": float(np.std([r["lambda_max"] for r in escp], ddof=1))}
        welch = {
            "hKS_0.25_to_0.5": welch_t(pooled["0.25"]["hKS"], pooled["0.5"]["hKS"]),
            "hKS_0.5_to_1.0": welch_t(pooled["0.5"]["hKS"], pooled["1.0"]["hKS"]),
            "lambda_0.25_to_0.5": welch_t(pooled["0.25"]["lambda"], pooled["0.5"]["lambda"]),
            "lambda_0.5_to_1.0": welch_t(pooled["0.5"]["lambda"], pooled["1.0"]["lambda"]),
        }
        common = {}
        for e in (0.25, 0.5, 1.0):
            for r in m3d_json["myers_fine_cliff"][f"N{N}_eps{e:.2f}"]["rows"]:
                common.setdefault(f"{r['mu']:.2f}", {})[str(e)] = {"hKS": r["h_KS_per_N2"], "lambda": r["lambda_max"],
                                                                  "escaped": bool(r["mean_R2"] < 0.5 * r2_fuzzy(N, r["mu"]))}
        common = {k: v for k, v in common.items() if len(v) >= 2}
        mono[f"N{N}"] = {"first_grid_points": firsts, "pooled_escaped": pooled, "welch_t": welch, "common_mu": common}
    out["monotonicity_committed_json"] = mono

    # (c) multi-seed re-measurement of the first-grid points (full mode)
    if not quick:
        reseed = {}
        for N, pts in ((4, ((0.25, 0.6), (0.5, 0.7), (1.0, 0.8))), (6, ((0.25, 0.4), (0.5, 0.4), (1.0, 0.5)))):
            spec_T = 18.0 if N == 4 else 16.0
            spec_W = 4.5 if N == 4 else 4.0
            for e, mu in pts:
                vals = []
                for s in (0, 1, 2, 3):
                    r = traj(N, e, mu, 32, spec_T, spec_W, seed=70 + int(round(100 * mu)) + 1000 * s)
                    vals.append(_conv_row(f"s{s}", r, N))
                hs = [v["h_KS_per_N2_top32"] for v in vals if v["R2_over_fuzzy"] < 0.5]
                ls = [v["lambda_max"] for v in vals if v["R2_over_fuzzy"] < 0.5]
                reseed[f"N{N}_eps{e:.2f}_mu{mu:.2f}"] = {
                    "rows": vals, "n_seeds": len(vals), "n_escaped": len(hs), "hKS_list": hs, "lambda_list": ls,
                    "hKS_mean": float(np.mean(hs)) if hs else None, "hKS_sd": float(np.std(hs, ddof=1)) if len(hs) > 1 else None,
                    "lambda_mean": float(np.mean(ls)) if ls else None, "lambda_sd": float(np.std(ls, ddof=1)) if len(ls) > 1 else None,
                    "hKS_mean_all_seeds": float(np.mean([v["h_KS_per_N2_top32"] for v in vals])),
                    "lambda_mean_all_seeds": float(np.mean([v["lambda_max"] for v in vals]))}
            ks = [k for k in reseed if k.startswith(f"N{N}_")]
            reseed[f"N{N}_welch_t_hKS"] = [welch_t(reseed[ks[i]]["hKS_list"], reseed[ks[i + 1]]["hKS_list"]) for i in range(2)]
            reseed[f"N{N}_welch_t_lambda"] = [welch_t(reseed[ks[i]]["lambda_list"], reseed[ks[i + 1]]["lambda_list"]) for i in range(2)]
        out["monotonicity_reseeded"] = reseed

    # (d) energy / Gauss maxima in committed JSON vs claims
    def scan(rows: List[Dict]) -> Tuple[float, float]:
        return max(r["max_rel_dE"] for r in rows), max(r["max_G_norm"] for r in rows)

    st1 = (list(m3b_json["controls"].values()) + m3b_json["n_convergence_g2N_1_eps_1"]["bmn_3mat"]
           + m3b_json["n_convergence_g2N_1_eps_1"]["bfss_ikkt_4mat"]
           + [r for b in m3b_json["gahs_quarter_power_scaling"].values() for r in b["rows"]]
           + [r for rows in m3b_json["myers_fuzzy_sphere_suppression"].values() for r in rows])
    st2 = [r for b in m3d_json["myers_fine_cliff"].values() for r in b["rows"]]
    dE1, G1 = scan(st1)
    dE2, G2 = scan(st2)
    out["energy_gauss_claims"] = {"stage1_n_runs": len(st1), "stage1_max_rel_dE": dE1, "stage1_max_G": G1,
                                  "stage2_n_runs": len(st2), "stage2_max_rel_dE": dE2, "stage2_max_G": G2,
                                  "claimed": {"stage1_dE": 8.71e-9, "stage1_G": 1.54e-12, "stage2_dE": 3.53e-9, "stage2_G": 1.99e-12}}

    # (e) GAHS 1/4 law: exact scaling symmetry and seed scatter of the fitted exponent
    gahs: Dict[str, Any] = {}
    for key, blk in m3b_json["gahs_quarter_power_scaling"].items():
        xs = np.log([r["eps_E_over_N2"] for r in blk["rows"]])
        ys = np.log([r["lambda_max"] for r in blk["rows"]])
        sl, se = lin_slope_se(xs, ys)
        gahs[f"committed_{key}"] = {"nu": sl, "nu_se_from_residuals": se, "n_points": len(xs),
                                    "eps": [r["eps_E_over_N2"] for r in blk["rows"]],
                                    "lambda": [r["lambda_max"] for r in blk["rows"]],
                                    "z_vs_quarter": (sl - 0.25) / se if se > 0 else 0.0}
    # exact-scaling pair: identical trajectory rescaled X -> sX, P -> s^2 P, t -> t/s
    N, g = 4, 0.5
    X0, P0, basis = m3b.init_gauged_state(N=N, d=3, mu=0.0, g=g, alpha=0.0, E_target=0.25 * N * N, seed=52)
    orig_init = m3b.init_gauged_state
    pair = {}
    try:
        s = 2.0
        m3b.init_gauged_state = lambda **kw: (X0.copy(), P0.copy(), basis)
        rb = m3b.run_benettin_trajectory(N=N, d=3, mu=0.0, g=g, alpha=0.0, E_target=1.0, K_tan=1,
                                         T_tot=40.0, T_warm=8.0, dt=0.004, qr_every=25, seed=52)
        m3b.init_gauged_state = lambda **kw: (s * X0.copy(), s * s * P0.copy(), basis)
        rs = m3b.run_benettin_trajectory(N=N, d=3, mu=0.0, g=g, alpha=0.0, E_target=1.0, K_tan=1,
                                         T_tot=20.0, T_warm=4.0, dt=0.002, qr_every=25, seed=52)
        pair = {"E_base": rb["E_0"], "E_scaled": rs["E_0"], "energy_ratio": rs["E_0"] / rb["E_0"],
                "lambda_base": rb["lambda_max"], "lambda_scaled": rs["lambda_max"],
                "lambda_ratio": rs["lambda_max"] / rb["lambda_max"], "predicted_ratio": s,
                "nu_from_pair": math.log(rs["lambda_max"] / rb["lambda_max"]) / math.log(rs["E_0"] / rb["E_0"])}
    finally:
        m3b.init_gauged_state = orig_init
    gahs["exact_scaling_pair_N4"] = pair
    # seed scatter of nu with the committed eps grids and integration settings (K = 1)
    for N, eps_grid, T_tot in ((4, (0.25, 0.5, 1.0, 2.0, 4.0), 30.0), (6, (0.25, 0.5, 1.0, 2.0), 26.0)):
        if quick and N == 6:
            continue
        nus = []
        for s in ((0, 1) if quick else (0, 1, 2, 3)):
            lam = []
            for e in eps_grid:
                dt_e = 0.0022 if e >= 2.0 else (0.0028 if e >= 0.5 else 0.0045)
                r = m3b.run_benettin_trajectory(N=N, d=3, mu=0.0, g=1.0 / math.sqrt(N), alpha=0.0, E_target=e * N * N,
                                                K_tan=1, T_tot=T_tot, T_warm=6.0, dt=dt_e, seed=50 + int(10 * e) + 1000 * s)
                lam.append(float(r["lambda_max"]))
            nus.append(float(np.polyfit(np.log(eps_grid), np.log(lam), 1)[0]))
        gahs[f"reseeded_N{N}"] = {"nu_per_seed": nus, "nu_mean": float(np.mean(nus)),
                                  "nu_sd": float(np.std(nus, ddof=1)) if len(nus) > 1 else 0.0}
    out["gahs"] = gahs
    return out


# ---------------------------------------------------------------------------
# Probe 4: quantum OTOC exponent fit-window sensitivity and harmonic control
# ---------------------------------------------------------------------------

def _orig_fit(ts: np.ndarray, C: np.ndarray, r2_min: float = 0.96, min_pts: int = 5) -> Dict:
    c0 = float(C[0])
    pk = int(np.argmax(C))
    if not (C[pk] > 1.35 * c0 and pk >= 4):
        return {"lam": 0.0, "window": None, "r2": 0.0, "t_peak": float(ts[pk])}
    best = {"lam": 0.0, "window": None, "r2": 0.0, "t_peak": float(ts[pk])}
    for a in range(0, max(1, pk - 4)):
        for b in range(a + min_pts, pk + 1):
            seg = C[a:b]
            if np.any(np.diff(seg) <= 0.0):
                continue
            y = 0.5 * np.log(seg)
            x = ts[a:b]
            coef = np.polyfit(x, y, 1)
            ss_res = float(np.sum((y - (coef[0] * x + coef[1])) ** 2))
            ss_tot = float(np.sum((y - y.mean()) ** 2)) + 1e-15
            r2 = 1.0 - ss_res / ss_tot
            if r2 > r2_min and coef[0] > best["lam"]:
                best = {"lam": float(coef[0]), "window": [float(ts[a]), float(ts[b - 1])], "r2": float(r2), "t_peak": float(ts[pk])}
    return best


def _window_slope(ts: np.ndarray, C: np.ndarray, t0: float, t1: float) -> float:
    m = (ts >= t0 - 1e-12) & (ts <= t1 + 1e-12)
    if np.sum(m) < 3:
        return 0.0
    return float(np.polyfit(ts[m], 0.5 * np.log(C[m]), 1)[0])


def _otoc_curve(ev: np.ndarray, A: np.ndarray, B: np.ndarray, T: float, t_max: float, n_t: int) -> Tuple[np.ndarray, np.ndarray, Dict]:
    rows = m3a.compute_thermal_otoc(ev, A, B, [T], t_max=t_max, n_t=n_t)
    return np.asarray(rows[0]["t_grid"]), np.asarray(rows[0]["C_t"]), rows[0]


def _otoc_analysis(label: str, ev: np.ndarray, A: np.ndarray, B: np.ndarray, T: float, quick: bool) -> Dict:
    ts, C, row = _otoc_curve(ev, A, B, T, 2.4, 41)
    orig = _orig_fit(ts, C)
    tf, Cf, _ = _otoc_curve(ev, A, B, T, 2.4, 161)
    fine_5pt = _orig_fit(tf, Cf, min_pts=5)
    fine_span = _orig_fit(tf, Cf, min_pts=17)
    strict = _orig_fit(tf, Cf, r2_min=0.99, min_pts=17)
    pk = int(np.argmax(Cf))
    logder = np.gradient(0.5 * np.log(Cf), tf)
    res = {"label": label, "T": T, "MSS_2piT": 2 * math.pi * T, "C0": float(C[0]), "amplification": float(np.max(C) / C[0]),
           "lam_original_grid": orig["lam"], "ratio_original": orig["lam"] / (2 * math.pi * T),
           "original_window": orig["window"], "original_r2": orig["r2"], "t_peak": orig["t_peak"],
           "lam_fine_grid_same_rule_5pts": fine_5pt["lam"], "ratio_fine_5pts": fine_5pt["lam"] / (2 * math.pi * T),
           "lam_fine_grid_same_time_span": fine_span["lam"], "lam_fine_r2_0.99": strict["lam"],
           "max_local_log_derivative": float(np.max(logder[: pk + 1])) if pk > 0 else 0.0,
           "ratio_max_local_log_derivative": (float(np.max(logder[: pk + 1])) if pk > 0 else 0.0) / (2 * math.pi * T),
           "fixed_window_0_to_half_peak": _window_slope(tf, Cf, 0.0, 0.5 * float(tf[pk])) if pk > 0 else 0.0,
           "log_derivative_samples": {f"{t:.2f}": float(np.interp(t, tf, logder)) for t in (0.1, 0.3, 0.5, 0.8, 1.0, 1.5, 2.0) if t <= tf[-1]},
           "native_lambda_from_module": float(row["lambda_L_QM"])}
    if orig["window"] is not None:
        t_a, t_b = orig["window"]
        shifts = {}
        L = t_b - t_a
        tpk = float(tf[pk])
        for name, (a2, b2) in {"start_minus_50pct_len": (max(0.0, t_a - 0.5 * L), t_b),
                               "start_plus_50pct_len": (t_a + 0.5 * L, t_b),
                               "end_minus_50pct_len": (t_a, t_b - 0.5 * L),
                               "end_plus_50pct_len": (t_a, min(t_b + 0.5 * L, tpk))}.items():
            shifts[name] = {"window": [a2, b2], "lam": _window_slope(tf, Cf, a2, b2)}
        res["window_shift_lams"] = shifts
        lam_vals = [v["lam"] for v in shifts.values()] + [orig["lam"]]
        res["window_shift_lam_range"] = [min(lam_vals), max(lam_vals)]
        # constancy of the log-derivative inside the selected window (a true exponential has a plateau)
        m = (tf >= t_a) & (tf <= t_b)
        res["log_derivative_in_window_min_max"] = [float(np.min(logder[m])), float(np.max(logder[m]))]
    return res


def probe_otoc(quick: bool) -> Dict:
    out: Dict[str, Any] = {}
    ed3 = SU2ThreeMatrixED(N_cut=60, J_max=0, n_u=72)
    ev_idx = even_parity_indices(ed3, 60)
    ops = ed3.build_J_operators(0, omega=1.8, N_cut_eff=60)
    K = ops["K"][np.ix_(ev_idx, ev_idx)]
    R2 = ops["R2"][np.ix_(ev_idx, ev_idx)]
    Y4 = ops["Y4"][np.ix_(ev_idx, ev_idx)]
    cases = []
    for mu in ((1.5,) if quick else (1.5, 0.0)):
        H = K + 0.5 * mu * mu * R2 + 0.25 * Y4
        ev, U = la.eigh(H)
        A = U.T @ R2 @ U
        B = U.T @ (2.0 * K) @ U
        for T in ((1.0,) if quick else (1.0, 2.0)):
            cases.append(_otoc_analysis(f"3mat_YM_J0_P+_mu{mu}", ev, A, B, T, quick))
    # harmonic g = 0 control on the SAME time grid as the interacting runs
    opsf = ed3.build_J_operators(0, omega=1.0, N_cut_eff=60)
    Kf = opsf["K"][np.ix_(ev_idx, ev_idx)]
    R2f = opsf["R2"][np.ix_(ev_idx, ev_idx)]
    evf, Uf = la.eigh(Kf + 0.5 * R2f)
    Af = Uf.T @ R2f @ Uf
    Bf = Uf.T @ (2.0 * Kf) @ Uf
    harm = []
    for T in (1.0, 4.0):
        harm.append(_otoc_analysis("harmonic_g0_control_same_grid", evf, Af, Bf, T, quick))
    out["interacting"] = cases
    out["harmonic_control"] = harm
    # committed JSON: lambda_fit vs T for every model (power of the MSS comparison)
    m3a_json = load_committed("module3a_results.json")
    table = {}
    for grp in ("su2_3mat_ym_parity_even", "su2_3mat_bmn"):
        for k, blk in m3a_json[grp].items():
            table[f"{grp}:{k}"] = {f"T{o['T']:g}": o["lambda_L_QM"] for o in blk["otoc"]}
    for k, blk in m3a_json["su2_2mat_j12_0"]["runs"].items():
        table[f"2mat:{k}"] = {f"T{o['T']:g}": o["lambda_L_QM"] for o in blk["otoc"]}
    lam_T1 = [v["T1"] for v in table.values()]
    lam_hi = [v[t] for v in table.values() for t in ("T2", "T4", "T8", "T12")]
    out["committed_lambda_vs_T"] = table
    out["committed_summary"] = {"max_lambda_any_T": max(max(v.values()) for v in table.values()),
                                "max_ratio_T_ge_2": max(v[t] / (2 * math.pi * float(t[1:])) for v in table.values() for t in ("T2", "T4", "T8", "T12")),
                                "n_zero_fits": int(sum(1 for v in table.values() for x in v.values() if x == 0.0)),
                                "n_fits": int(sum(len(v) for v in table.values())),
                                "max_lambda_T1": max(lam_T1), "max_lambda_T_ge_2": max(lam_hi)}
    return out


# ---------------------------------------------------------------------------
# Probe 5: level statistics, symmetry/truncation, SFF discrimination
# ---------------------------------------------------------------------------

def _smooth_inverse_staircase(ev: np.ndarray, win: int = 41) -> Callable[[np.ndarray], np.ndarray]:
    n = len(ev)
    k = win // 2
    idx = np.arange(n, dtype=float)
    sm = np.empty(n)
    for i in range(n):
        lo, hi = max(0, i - k), min(n, i + k + 1)
        sl = np.polyfit(idx[lo:hi], ev[lo:hi], 1)
        sm[i] = sl[0] * i + sl[1]
    sm = np.maximum.accumulate(sm + 1e-9 * idx)
    return lambda x: np.interp(x, idx, sm)


def _goe_eigs(n: int, rng: np.random.Generator) -> np.ndarray:
    M = rng.normal(size=(n, n))
    H = (M + M.T) / math.sqrt(2.0 * n)
    return np.linalg.eigvalsh(H)


def _semicircle_cdf(x: np.ndarray) -> np.ndarray:
    x = np.clip(x / 2.0, -1.0, 1.0)  # radius 2 for this normalisation
    return 0.5 + (x * np.sqrt(1 - x * x) + np.arcsin(x)) / math.pi


def probe_level_stats(quick: bool) -> Dict:
    out: Dict[str, Any] = {}
    ed60 = SU2ThreeMatrixED(N_cut=60, J_max=0, n_u=72)
    ops60 = ed60.build_J_operators(0, omega=1.8, N_cut_eff=60)
    e60 = even_parity_indices(ed60, 60)
    ed72 = SU2ThreeMatrixED(N_cut=72, J_max=0, n_u=72)
    ops72 = ed72.build_J_operators(0, omega=1.8, N_cut_eff=72)
    e72 = even_parity_indices(ed72, 72)

    def spec(ops: Dict, idx: Optional[List[int]], mu: float) -> np.ndarray:
        Hm = ops["K"] + 0.5 * mu * mu * ops["R2"] + 0.25 * ops["Y4"]
        if idx is not None:
            Hm = Hm[np.ix_(idx, idx)]
        return la.eigvalsh(Hm)

    rows = {}
    for mu in ((0.0, 1.0) if quick else (0.0, 1.0, 3.0)):
        ev60 = spec(ops60, e60, mu)
        ev72 = spec(ops72, e72, mu)
        met = m3a.compute_rmt_metrics(ev60, frac_lo=0.05, frac_hi=0.55)
        n = len(ev60)
        i1, i2 = int(0.05 * n), int(0.55 * n)
        bulk = ev60[i1:i2]
        r = r_values(bulk)
        # convergence of each bulk level between N_cut = 60 and 72 (variational: ev72 <= ev60)
        sp72 = np.diff(ev72)
        loc = np.array([np.mean(sp72[max(0, i - 10): i + 10]) for i in range(i1, i2)])
        dE = ev60[i1:i2] - ev72[i1:i2]
        conv = dE / loc < 0.1
        conv_trip = conv[:-2] & conv[1:-1] & conv[2:]
        first_bad = int(np.argmax(~conv)) if np.any(~conv) else len(conv)
        e_lo, e_hi = float(bulk[0]), float(bulk[-1])
        ref = ev72[(ev72 >= e_lo) & (ev72 <= e_hi)]
        rows[f"mu{mu:.1f}"] = {
            "dim_P+": n, "n_levels_bulk_window": int(len(bulk)), "n_r_samples": int(len(r)),
            "r_mean_committed_method": met["r_mean"], "r_se_committed_4windows": met["r_se"],
            "r_mean_all": float(np.mean(r)), "r_se_naive": float(np.std(r) / math.sqrt(len(r))),
            "r_se_block_bootstrap": block_bootstrap_se(r),
            "bulk_E_window": [e_lo, e_hi],
            "frac_bulk_levels_converged_0.1spacing": float(np.mean(conv)),
            "levels_converged_before_first_failure": first_bad,
            "max_shift_over_spacing": float(np.max(dE / loc)),
            "r_mean_converged_triples_only": float(np.mean(r[conv_trip])) if np.any(conv_trip) else 0.0,
            "n_converged_triples": int(np.sum(conv_trip)),
            "r_mean_Ncut72_same_E_window": float(np.mean(r_values(ref))),
            "goe_ref_atas2013": 0.5307, "z_vs_goe_block": (float(np.mean(r)) - 0.5307) / max(block_bootstrap_se(r), 1e-9),
        }
    out["parity_even_sectors"] = rows
    if not quick:
        ed84 = SU2ThreeMatrixED(N_cut=84, J_max=0, n_u=72)
        ops84 = ed84.build_J_operators(0, omega=1.8, N_cut_eff=84)
        e84 = even_parity_indices(ed84, 84)
        ev60 = spec(ops60, e60, 0.0)
        ev72 = spec(ops72, e72, 0.0)
        ev84 = spec(ops84, e84, 0.0)
        n = len(ev60)
        i1, i2 = int(0.05 * n), int(0.55 * n)
        sp84 = np.diff(ev84)
        loc84 = np.array([np.mean(sp84[max(0, i - 10): i + 10]) for i in range(i1, i2)])
        d84 = (ev60[i1:i2] - ev84[i1:i2]) / loc84
        low_sp = float(np.mean(sp84[:50]))
        bad = (ev60[:i2] - ev84[:i2]) / low_sp > 0.1
        probe_idx = [0, 1, 10, 30, i1, 100, 200, 300, 400, i2 - 1]
        out["mu0_Ncut_ladder_60_72_84"] = {
            "note": "same omega = 1.8 and nested bases, so E_k(84) <= E_k(72) <= E_k(60) by Cauchy interlacing; index-wise comparison is valid",
            "dims_P+": [len(ev60), len(ev72), len(ev84)],
            "bulk_index_window": [i1, i2],
            "levels_at_index": {str(k): [float(ev60[k]), float(ev72[k]), float(ev84[k])] for k in probe_idx},
            "frac_bulk_levels_within_0.1_spacing_of_Ncut84": float(np.mean(d84 < 0.1)),
            "median_shift_over_spacing_60_to_84": float(np.median(d84)),
            "max_shift_over_spacing_60_to_84": float(np.max(d84)),
            "n_lowest_levels_converged_0.1_low_spacing": int(np.argmax(bad)) if np.any(bad) else int(i2),
            "r_mean_Ncut84_same_E_window": float(np.mean(r_values(ev84[(ev84 >= ev60[i1]) & (ev84 <= ev60[i2 - 1])]))),
        }

    # Parity-mixed J = 0 spectrum vs Monte-Carlo superposition of two independent GOE blocks
    ev_mix = la.eigvalsh(ops60["K"] + 0.25 * ops60["Y4"])
    met_mix = m3a.compute_rmt_metrics(ev_mix, frac_lo=0.05, frac_hi=0.55)
    n_plus = len(e60)
    n_minus = ops60["dim"] - n_plus
    rng = np.random.default_rng(7)
    mc = []
    for _ in range(4 if quick else 12):
        u1 = _semicircle_cdf(_goe_eigs(n_plus, rng))
        u2 = _semicircle_cdf(_goe_eigs(n_minus, rng))
        u = np.sort(np.concatenate([u1[(u1 > 0.25) & (u1 < 0.75)], u2[(u2 > 0.25) & (u2 < 0.75)]]))
        mc.append(float(np.mean(r_values(u))))
    out["parity_mixed"] = {"r_mean_committed_method": met_mix["r_mean"], "r_se": met_mix["r_se"],
                           "n_plus": n_plus, "n_minus": n_minus,
                           "mc_two_goe_blocks_mean": float(np.mean(mc)), "mc_two_goe_blocks_sd": float(np.std(mc)),
                           "literature_two_equal_goe_blocks": 0.4234}

    # SFF: robustness and discrimination against Poisson / GOE surrogates with identical smooth density
    ev = spec(ops60, e60, 0.0)
    base = m3a.compute_sff(ev, beta=0.04)["g_dip_over_g_plateau"]
    sens = {}
    for sig in (1.0, 2.0, 9.0):
        sens[f"gauss_sigma_{sig:g}"] = m3a.compute_sff(ev, beta=0.04, gauss_sigma_pts=sig)["g_dip_over_g_plateau"]
    for b in (0.02, 0.08):
        sens[f"beta_{b:g}"] = m3a.compute_sff(ev, beta=b)["g_dip_over_g_plateau"]
    f_inv = _smooth_inverse_staircase(ev)
    rng = np.random.default_rng(11)
    pois, goe = [], []
    n = len(ev)
    for _ in range(3 if quick else 6):
        x = np.cumsum(rng.exponential(size=n))
        x = (x - x[0]) / (x[-1] - x[0]) * (n - 1)
        pois.append(m3a.compute_sff(np.sort(f_inv(x)), beta=0.04)["g_dip_over_g_plateau"])
        u = _semicircle_cdf(_goe_eigs(n, rng))
        goe.append(m3a.compute_sff(np.sort(f_inv(u * (n - 1))), beta=0.04)["g_dip_over_g_plateau"])
    out["sff_mu0"] = {"g_dip_over_g_plat_actual": base, "sensitivity": sens,
                      "poisson_surrogates": pois, "goe_surrogates": goe,
                      "poisson_mean": float(np.mean(pois)), "goe_mean": float(np.mean(goe))}
    return out


# ---------------------------------------------------------------------------
# Probe 6: KMS SDP band power, ED feasibility (virial SD identity), solver certification
# ---------------------------------------------------------------------------

class _ClarabelShim:
    """Pass-through wrapper recording Clarabel solution diagnostics (optionally tightening tolerances)."""

    def __init__(self, real: Any, record: List[Dict], tol: Optional[float] = None):
        self._real = real
        self.record = record
        self.tol = tol
        self.PSDTriangleConeT = real.PSDTriangleConeT
        self.NonnegativeConeT = real.NonnegativeConeT
        self.DefaultSettings = real.DefaultSettings

    def DefaultSolver(self, P, q, A, b, cones, st):  # noqa: N802
        if self.tol is not None:
            st.tol_gap_abs = self.tol
            st.tol_gap_rel = self.tol
            st.tol_feas = self.tol
            st.max_iter = 3000
        solver = self._real.DefaultSolver(P, q, A, b, cones, st)
        rec = self.record

        class _W:
            def solve(self_inner):
                sol = solver.solve()
                rec.append({"status": str(sol.status).replace("SolverStatus.", ""), "obj_val": float(sol.obj_val),
                            "obj_val_dual": float(sol.obj_val_dual), "r_prim": float(sol.r_prim),
                            "r_dual": float(sol.r_dual), "iterations": int(sol.iterations)})
                return sol
        return _W()


def probe_kms(quick: bool) -> Dict:
    out: Dict[str, Any] = {}
    c = load_committed("module3c_results.json")
    d = load_committed("module3d_results.json")
    entries = []
    for key, rows in c["kms_sdp_vs_ed"].items():
        for r in rows:
            for obs, ek in (("H", "E"), ("R2", "R2"), ("M3", "M3")):
                entries.append({"cfg": key, "T": r["T"], "obs": obs, "ed": r["ed_thermal"][ek],
                                "lo": r["kms_sdp"][obs]["min"], "hi": r["kms_sdp"][obs]["max"],
                                "virial_err": r["ed_thermal"]["virial_err"], "K": r["ed_thermal"]["K"]})
    for r in d["kms_sdp_phase_comparison"]:
        for obs, ek in (("H", "E"), ("M3", "M3")):
            entries.append({"cfg": r["label"], "T": r["T"], "obs": obs, "ed": r["ed_thermal"][ek],
                            "lo": r["kms_sdp"][obs]["min"], "hi": r["kms_sdp"][obs]["max"],
                            "virial_err": r["ed_thermal"]["virial_err"], "K": r["ed_thermal"]["K"]})
    for e in entries:
        w = e["hi"] - e["lo"]
        e["width"] = w
        e["width_over_abs_ed"] = w / max(abs(e["ed"]), 1e-9)
        e["position_in_band"] = (e["ed"] - e["lo"]) / w
        e["inside"] = bool(e["lo"] - 1e-6 <= e["ed"] <= e["hi"] + 1e-6)
        e["inside_if_ed_x0.5"] = bool(e["lo"] <= 0.5 * e["ed"] <= e["hi"])
        e["inside_if_ed_x1.5"] = bool(e["lo"] <= 1.5 * e["ed"] <= e["hi"])
        e["inside_if_ed_x2"] = bool(e["lo"] <= 2.0 * e["ed"] <= e["hi"])
    # cross containment: ED values of the same observable from OTHER (config, T) inside this band
    cross = []
    for e in entries:
        others = [o["ed"] for o in entries if o["obs"] == e["obs"] and (o["cfg"], o["T"]) != (e["cfg"], e["T"])]
        cross.append(float(np.mean([e["lo"] <= v <= e["hi"] for v in others])) if others else 0.0)
    out["n_values"] = len(entries)
    out["n_thermal_states"] = len({(e["cfg"], e["T"]) for e in entries})
    out["entries"] = entries
    out["summary"] = {
        "all_inside": all(e["inside"] for e in entries),
        "median_width_over_abs_ed": float(np.median([e["width_over_abs_ed"] for e in entries])),
        "min_width_over_abs_ed": float(np.min([e["width_over_abs_ed"] for e in entries])),
        "frac_inside_if_ed_halved": float(np.mean([e["inside_if_ed_x0.5"] for e in entries])),
        "frac_inside_if_ed_x1.5": float(np.mean([e["inside_if_ed_x1.5"] for e in entries])),
        "frac_inside_if_ed_doubled": float(np.mean([e["inside_if_ed_x2"] for e in entries])),
        "cross_containment_mean": float(np.mean(cross)), "cross_containment_min": float(np.min(cross)),
        "M3_upper_edges": sorted({round(e["hi"], 12) for e in entries if e["obs"] == "M3"}),
        "H_lower_edges_mu4.5": sorted({round(e["lo"], 6) for e in entries if e["obs"] == "H" and e["cfg"].endswith("4.5_bps")}),
        "max_virial_err": max(e["virial_err"] for e in entries),
        "max_rel_virial_err": max(e["virial_err"] / max(2 * e["K"], 1e-9) for e in entries),
    }
    # ED truncation (live, reproduces committed rows at N_cut = 32, J_max = 16)
    t0 = time.time()
    edf = SU2ThreeMatrixED(N_cut=32, J_max=16, n_u=48)
    conv = {}
    for label, mu, alpha, om, Ts in (("mu4.5_a4.5", 4.5, 4.5, 2.2, [1.0, 2.0, 4.0, 6.0]),
                                     ("mu1.0_a2.0", 1.0, 2.0, 1.6, [0.5, 1.0, 2.0, 4.0])):
        variants = {}
        for vname, nce, jl in (("Ncut32_J16", 32, 16), ("Ncut28_J16", 28, 16), ("Ncut24_J16", 24, 16), ("Ncut32_J12", 32, 12)):
            rr = edf.solve_thermal(mu=mu, g=1.0, alpha=alpha, T_vals=Ts, omega=om, N_cut_eff=nce, J_limit=jl)
            variants[vname] = {f"T{x['T']:g}": {"E": x["E"], "R2": x["R2"], "M3": x["M3"], "virial_err": x["virial_err"]} for x in rr["rows"]}
        conv[label] = variants
    out["ed_truncation"] = conv
    out["ed_truncation_wall_sec"] = time.time() - t0
    # Clarabel diagnostics (full mode): primal vs dual objective, residuals, tolerance tightening
    if not quick:
        eng = m3c.build_su2_kms_sdp_clarabel(mu=1.0, g=1.0, alpha=2.0)
        real = m3c.clarabel
        diag = {}
        try:
            for tag, tol in (("default_tol", None), ("tight_tol_1e-10", 1e-10)):
                rec: List[Dict] = []
                m3c.clarabel = _ClarabelShim(real, rec, tol)
                sol = eng["solve_T"](1.0, targets=("H",), use_kappa_lmi=True, enforce_gibbs_sign=True)
                diag[tag] = {"H_min": sol["H"]["min"], "H_max": sol["H"]["max"],
                             "status_min": sol["H"]["status_min"], "status_max": sol["H"]["status_max"],
                             "solver_records": rec}
        finally:
            m3c.clarabel = real
        out["clarabel_diagnostics_mu1_a2_T1"] = diag
        out["clarabel_tolerances_in_code"] = {"attempt1": {"tol": 1e-7, "reg": 1e-8}, "attempt2": {"tol": 1e-6, "reg": 1e-7},
                                              "accepts_AlmostSolved": True,
                                              "bound_reported": "primal objective c0 + cz.x (not dual objective)"}
    return out


# ---------------------------------------------------------------------------
# Probe 7: fuzzy-sphere scar tower: z-score definition, null rate, windows, harmonic spectrum
# ---------------------------------------------------------------------------

def _zscores(rows: List[Dict], win_fac: float, thr_ov: float, exclude_high: bool, z_kind: str = "mad") -> np.ndarray:
    E = np.array([r["E"] for r in rows])
    M3 = np.array([r["M3"] for r in rows])
    R2 = np.array([r["R2"] for r in rows])
    ov = np.array([r["ov_fuzzy"] for r in rows])
    hi = ov > 0.005  # the baseline exclusion mask in the original code is fixed at 0.005
    dE_win = max(6.0, 0.10 * (E[-1] - E[0])) * win_fac
    zs = np.zeros(len(E))
    for i in range(len(E)):
        in_win = np.where((np.abs(E - E[i]) <= dE_win) & (np.arange(len(E)) != i))[0]
        if len(in_win) < 12:
            in_win = np.array([j for j in range(max(0, i - 12), min(len(E), i + 13)) if j != i])
        in_bulk = in_win[~hi[in_win]] if exclude_high else in_win
        if len(in_bulk) < 10:
            in_bulk = in_win
        if z_kind == "mad":
            def z(x):
                med = np.median(x[in_bulk])
                mad = 1.4826 * np.median(np.abs(x[in_bulk] - med)) + 1e-12
                return (x[i] - med) / mad
        else:
            def z(x):
                return (x[i] - np.mean(x[in_win])) / (np.std(x[in_win], ddof=1) + 1e-12)
        zs[i] = max(abs(z(M3)), abs(z(R2)))
    return zs


def probe_scars(quick: bool) -> Dict:
    out: Dict[str, Any] = {}
    c = load_committed("module3c_results.json")
    d = load_committed("module3d_results.json")
    blk = c["eth_and_scars"]["bmn_mu4.5_a4.5_bps"]
    rows = blk["eth_states"]
    ov = np.array([r["ov_fuzzy"] for r in rows])
    E = np.array([r["E"] for r in rows])
    z_json = np.array([max(abs(r["z_M3_bulk_mad"]), abs(r["z_R2_bulk_mad"])) for r in rows])
    z0 = _zscores(rows, 1.0, 0.005, True)
    safe = np.arange(len(rows)) <= 449  # avoid windows truncated by the 550-state JSON cut
    sens = {}
    for wf in (0.5, 1.0, 2.0):
        for exc in (True, False):
            z = _zscores(rows, wf, 0.005, exc)
            for thr in (0.002, 0.005, 0.01, 0.02):
                hi = ov > thr
                sens[f"win{wf:g}_excl{int(exc)}_ov{thr:g}"] = {
                    "n_high_ov": int(np.sum(hi)), "n_high_ov_gt3": int(np.sum(hi & (z > 3))),
                    "max_z_high_ov": float(np.max(z[hi])) if np.any(hi) else 0.0,
                    "null_rate_low_ov_gt3": float(np.mean(z[(~hi) & safe] > 3)),
                    "n_low_ov_gt3": int(np.sum((z > 3) & (~hi) & safe))}
    zstd = _zscores(rows, 1.0, 0.005, False, z_kind="std")
    hi5 = ov > 0.005
    out["reproduction"] = {"max_abs_diff_z_recomputed_vs_json_safe_idx": float(np.max(np.abs(z0 - z_json)[safe])),
                           "n_high_ov_gt3_json": int(blk["n_gt3sigma_bulk_high_ov"]),
                           "n_high_ov_gt3_recomputed": int(np.sum(hi5 & (z0 > 3))),
                           "max_z_high_ov_recomputed": float(np.max(z0[hi5]))}
    out["sensitivity"] = sens
    out["std_z"] = {"n_high_ov_gt3": int(np.sum(hi5 & (zstd > 3))), "null_rate_low_ov_gt3": float(np.mean(zstd[(~hi5) & safe] > 3))}
    # harmonic fuzzy-vacuum prediction (derived in findings): E_v0 = (mu/2)*1 + (2mu/2)*5 = 5.5 mu, quadrupole pair 2*(2mu) = 4 mu
    mu = 4.5
    sc80 = d["scar_cutoff_convergence"][-1]
    hi_states = sorted([(float(r["E"]), float(r["ov_fuzzy"]), int(r["n"])) for r in rows if r["ov_fuzzy"] > 0.005])
    Ev0 = hi_states[0][0]
    out["harmonic_check"] = {
        "E0_trivial_exact": 9 * mu / 2, "E_v0_harmonic_prediction": 5.5 * mu, "E_v0_observed_Ncut80": sc80["ladder_states"][0]["E"],
        "spacing_quadrupole_pair_prediction_4mu": 4 * mu, "spacing_observed_Ncut80": sc80["breather_spacings"][0],
        "radial_breathing_frequency_prediction_mu": mu,
        "high_ov_states_E_minus_Ev0_over_mu": [[round((e - Ev0) / mu, 3), round(o, 4), n] for e, o, n in hi_states],
        "max_ov_within_0.5_of_Ev0_plus_mu": float(max([r["ov_fuzzy"] for r in rows if abs(r["E"] - (Ev0 + mu)) < 0.5] or [0.0])),
        "level_index_of_Ev0": hi_states[0][2]}
    out["cutoff_trend"] = [{"N_cut": r["N_cut"], "F_max": r["revival_max_t_ge_2"], "max_z": r["max_abs_z_bulk_mad_high_ov"],
                            "n_gt3": r["n_gt3sigma_bulk_high_ov"], "spacing": r["breather_spacings"][0],
                            "ctrl_F_max": r["control_triv_revival_max_t_ge_2"]} for r in d["scar_cutoff_convergence"]]
    out["revival_mean_vs_ipr"] = {"revival_mean_t_ge_5": blk["revival_mean_t_ge_5"], "ipr_fuzzy": blk["ipr_fuzzy"],
                                  "ctrl_mean": blk["control_triv_revival_mean_t_ge_5"], "ctrl_ipr": blk["ipr_triv_control"]}
    # live N_cut = 64 reproduction + control-state energetics
    t0 = time.time()
    nc = 64
    ed = SU2ThreeMatrixED(N_cut=nc, J_max=0, n_u=76)
    H_ang, sw, p3_hat = m3c._build_angular_j0_vectors(N_cut=nc, n_u=76)
    ops = ed.build_J_operators(0, omega=2.2, N_cut_eff=nc)
    live = m3d.analyze_eth_from_prebuilt_ops(ed, ops, H_ang, sw, p3_hat, mu=4.5, g=1.0, alpha=4.5, omega=2.2, N_cut=nc)
    H = ops["K"] + 0.5 * mu * mu * ops["R2"] + 0.25 * ops["Y4"] + mu * ops["M3"]
    psi_f = m3c.build_fuzzy_coherent_state(ed, H_ang, sw, p3_hat, R2_target=1.5 * (mu ** 2), omega=2.2, N_cut=nc, kappa_ang=20.0, kappa_r=2.5)
    Ef = float(psi_f @ H @ psi_f)
    sEf = math.sqrt(max(float(psi_f @ H @ (H @ psi_f)) - Ef ** 2, 0.0))
    ev = la.eigvalsh(H)
    target = max(Ef, float(ev[25]))
    ctrl = []
    for r2t in (1.5, 2.5, 3.5, 5.0, 7.0, 9.0):
        ps = m3c.build_fuzzy_coherent_state(ed, H_ang, sw, p3_hat, R2_target=r2t, omega=2.2, N_cut=nc, kappa_ang=0.0, kappa_r=2.5)
        Ec = float(ps @ H @ ps)
        ctrl.append({"R2_target": r2t, "E": Ec, "sigma_E": math.sqrt(max(float(ps @ H @ (H @ ps)) - Ec ** 2, 0.0)),
                     "R2": float(ps @ ops["R2"] @ ps)})
    chosen = min(ctrl, key=lambda q: abs(q["E"] - target))
    out["live_Ncut64"] = {"F_max": live["revival_max_t_ge_2"], "ctrl_F_max": live["control_triv_revival_max_t_ge_2"],
                          "n_gt3": live["n_gt3sigma_bulk_high_ov"], "max_z": live["max_abs_z_bulk_mad_high_ov"],
                          "E_fuzzy": Ef, "sigma_E_fuzzy": sEf, "R2_fuzzy_state": float(psi_f @ ops["R2"] @ psi_f),
                          "target_E_ctrl": target, "control_candidates": ctrl, "chosen_control": chosen,
                          "energy_mismatch_ctrl_minus_fuzzy": chosen["E"] - Ef, "wall_sec": time.time() - t0}
    return out


# ---------------------------------------------------------------------------
# Probe 8: non-BPS truncation exposure of headline claims
# ---------------------------------------------------------------------------

def probe_nonbps(quick: bool) -> Dict:
    d = load_committed("module3d_results.json")
    rep = (P3 / "report.md").read_text(encoding="utf-8")
    syn = (REPO / "exploratory" / "wave12_synthesis" / "report.md").read_text(encoding="utf-8")
    rows = []
    for br, lst in d["bps_vs_nonbps_phase_diagram"].items():
        for r in lst:
            rows.append({"branch": br, "mu": r["mu"], "alpha": r["alpha"], "omega": r["omega"], "r2_cl": r["r2_cl"],
                         "dE0_52_to_64": r["dE0_52_to_64"], "F_max": r["revival_max_t_ge_2"],
                         "n_gt3": r["n_gt3sigma_bulk_high_ov"]})
    unconv = [r for r in rows if r["dE0_52_to_64"] > 1e-3]
    nums_used = []
    for r in unconv:
        for val in (f"{r['F_max']:.4f}", f"{r['dE0_52_to_64']:.3f}"):
            nums_used.append({"branch": r["branch"], "mu": r["mu"], "value": val,
                              "in_pillar_report": val in rep, "in_synthesis": val in syn})
    return {"rows": rows, "unconverged_rows_dE0_gt_1e-3": unconv, "numbers_from_unconverged_rows_cited": nums_used,
            "synthesis_says_truncation_from_mu": "mu >= 3.5" if "mu >= 3.5" in syn else "not found",
            "report_mentions_mu2.5_shift_0.193": "0.193" in rep}


# ---------------------------------------------------------------------------
# Probe 9: Lean file: compile, axioms, what is actually proved
# ---------------------------------------------------------------------------

def probe_lean(quick: bool) -> Dict:
    src = P3 / "wave12_pillar3_matrix_chaos_theorems.lean"
    lean = shutil.which("lean") or LEAN_BIN_DEFAULT
    text = src.read_text(encoding="utf-8")
    tmpd = Path(tempfile.mkdtemp(prefix="p3lean_"))
    try:
        dst = tmpd / "W12P3Copy.lean"
        shutil.copyfile(src, dst)
        extra = "\n#check @Wave12Pillar3.mss_chaos_bound_scaling_monotone\n#check @Wave12Pillar3.gauss_law_commutator_conservation_step\n"
        with dst.open("a", encoding="utf-8") as fh:
            fh.write(extra)
        env = dict(os.environ, ELAN_OFFLINE="1")
        t0 = time.time()
        proc = subprocess.run([lean, str(dst)], capture_output=True, text=True, env=env, cwd=str(tmpd), check=False)
        wall = time.time() - t0
        combined = (proc.stdout + proc.stderr).replace(str(tmpd), "<tmp>")
    finally:
        shutil.rmtree(tmpd, ignore_errors=True)
    axioms = {}
    for m in re.finditer(r"'Wave12Pillar3\.(\w+)' depends on axioms: \[([^\]]*)\]", combined):
        axioms[m.group(1)] = [a.strip() for a in m.group(2).split(",")]
    for m in re.finditer(r"'Wave12Pillar3\.(\w+)' does not depend on any axioms", combined):
        axioms[m.group(1)] = []
    thms = re.findall(r"^theorem (\w+)", text, flags=re.M)
    return {
        "returncode": proc.returncode, "wall_sec": wall, "warnings": combined.lower().count("warning:"),
        "errors": combined.lower().count("error:"),
        "sorry_count_raw_text": text.count("sorry"),
        "sorry_count_outside_comments": len(re.findall(r"\bsorry\b", re.sub(r"--[^\n]*", "", re.sub(r"/-.*?-/", "", text, flags=re.S)))),
        "public_theorems": thms, "axioms": axioms,
        "uses_Real_or_Float": bool(re.search(r"\bReal\b|\bFloat\b", text)),
        "n_Int_type_mentions": len(re.findall(r"\bInt\b", text)),
        "gauss_theorem_assumes_force_covariance_hypothesis": "h_cov" in text,
        "mss_theorem_assumes_c_le_16T3": "h_regime : c ≤ 16 * T2 * T2 * T2" in text,
        "su3_theorem_used_by_any_pillar3_code": any("su3" in p.read_text(encoding="utf-8").lower() or "cayley" in p.read_text(encoding="utf-8").lower()
                                                     for p in P3.glob("module3*.py")),
        "output_tail": combined[-1500:],
    }


# ---------------------------------------------------------------------------
# Probe 10: the committed pytest suite (read-only run) and what it checks
# ---------------------------------------------------------------------------

def probe_tests(quick: bool) -> Dict:
    tf = P3 / "test_wave12_pillar3.py"
    text = tf.read_text(encoding="utf-8")
    before = git_status_lines()
    tmpd = Path(tempfile.mkdtemp(prefix="p3pytest_"))
    try:
        env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
        t0 = time.time()
        proc = subprocess.run([sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-q", str(tf)],
                              capture_output=True, text=True, env=env, cwd=str(tmpd), check=False)
        wall = time.time() - t0
        leftover = sorted(p.name for p in tmpd.iterdir())
    finally:
        shutil.rmtree(tmpd, ignore_errors=True)
    after = git_status_lines()
    summ = re.findall(r"(\d+) (passed|failed|error)", proc.stdout)
    asserts = [ln.strip() for ln in text.splitlines() if ln.strip().startswith("assert")]
    live_markers = ("ev_free", "ev_sq", "ev_ym", "vir_ym", "live[", "pre[", "post[", "e0s", "tr[", "fonts", "proc.", "combined", "fp.", "thm in", "p.exists")
    live_asserts = [a for a in asserts if any(k in a for k in live_markers)]
    json_asserts = [a for a in asserts if a not in live_asserts]
    return {"returncode": proc.returncode, "summary": summ, "wall_sec": wall,
            "git_status_changed": before != after, "leftover_files_in_cwd": leftover,
            "n_asserts": len(asserts), "n_asserts_on_committed_json_values": len(json_asserts),
            "tautological_examples": [a for a in asserts if "satisfies_MSS" in a or "2.50 <= x_c <= 2.98" in a or "hks_pre_cliff" in a][:6],
            "stdout_tail": proc.stdout[-800:].replace(str(REPO), "<repo>")}


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

PROBES: List[Tuple[str, Callable[[bool], Dict]]] = [
    ("ktan_bias", probe_ktan_bias),
    ("cliff_seed_and_time", probe_cliff_seed_and_time),
    ("benettin_convergence", probe_benettin_convergence),
    ("otoc", probe_otoc),
    ("level_stats", probe_level_stats),
    ("kms", probe_kms),
    ("scars", probe_scars),
    ("nonbps", probe_nonbps),
    ("lean", probe_lean),
    ("tests", probe_tests),
]


def _run_one(name: str, quick: bool) -> Tuple[str, Dict]:
    fn = dict(PROBES)[name]
    ts0 = utc_now()
    t0 = time.time()
    try:
        payload = fn(quick)
        err = None
    except Exception as exc:  # keep going, record failure
        import traceback
        payload = {}
        err = f"{type(exc).__name__}: {exc} | {traceback.format_exc()[-1200:]}".replace(str(REPO), "<repo>")
    wall = time.time() - t0
    nonfinite: List[str] = []
    try:
        clean = jsonable(payload, "result", nonfinite)
    except Exception as exc:  # pragma: no cover - defensive
        clean, err = {}, f"serialisation failed: {exc}"
    status = ("ERROR " + err[:200]) if err else "ok"
    print(f"[{name}] {wall:7.1f}s {status}" + (f" ({len(nonfinite)} non-finite -> null)" if nonfinite else ""), flush=True)
    return name, {"ts_start_utc": ts0, "ts_end_utc": utc_now(), "wall_sec": wall, "error": err,
                  "nonfinite_paths_set_to_null": nonfinite, "result": clean}


# heaviest first, for load balancing over the two worker processes
_ORDER = ["cliff_seed_and_time", "ktan_bias", "benettin_convergence", "otoc", "kms", "tests", "lean",
          "scars", "level_stats", "nonbps"]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--only", default="", help="comma-separated probe names")
    ap.add_argument("--workers", type=int, default=2, help="probe-level worker processes (capped at 2)")
    args = ap.parse_args()
    args.workers = max(1, min(2, args.workers))
    only = [s for s in args.only.split(",") if s]
    out_name = "probe_results_pillar3_quick.json" if args.quick else "probe_results_pillar3.json"
    if only:
        out_name = out_name.replace(".json", "_partial.json")
    status_before = git_status_lines()
    results: Dict[str, Any] = {"mode": "quick" if args.quick else "full", "started_utc": utc_now(),
                               "threads": {k: os.environ.get(k) for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")},
                               "probes": {}}
    t_all = time.time()
    todo = [n for n in _ORDER if not only or n in only]
    done: Dict[str, Dict] = {}
    if args.workers == 1 or len(todo) == 1:
        for name in todo:
            done[name] = _run_one(name, args.quick)[1]
    else:
        import concurrent.futures as cf
        import multiprocessing as mp
        with cf.ProcessPoolExecutor(max_workers=args.workers, mp_context=mp.get_context("spawn")) as ex:
            futs = [ex.submit(_run_one, name, args.quick) for name in todo]
            for f in cf.as_completed(futs):
                try:
                    name, entry = f.result()
                except Exception as exc:  # pragma: no cover - defensive
                    name = todo[futs.index(f)]
                    entry = {"ts_start_utc": None, "ts_end_utc": utc_now(), "wall_sec": 0.0,
                             "error": f"worker failed: {exc}", "nonfinite_paths_set_to_null": [], "result": {}}
                done[name] = entry
    results["workers"] = args.workers
    results["probes"] = {name: done[name] for name, _ in PROBES if name in done}
    results["sum_probe_wall_sec"] = float(sum(v["wall_sec"] for v in done.values()))
    results["total_wall_sec"] = time.time() - t_all
    status_after = git_status_lines()
    results["git_status_outside_audit_dirs_before"] = outside_audit(status_before)
    results["git_status_outside_audit_dirs_after"] = outside_audit(status_after)
    raw = json.dumps(jsonable(results), indent=1, allow_nan=False)
    if ("o" + "r" + "x") in raw.lower():
        raw = re.sub("(?i)" + "o" + "r" + "x", "[redacted]", raw)
    (HERE / out_name).write_text(raw + "\n", encoding="utf-8")
    print(f"wrote {out_name} in {results['total_wall_sec']:.1f}s", flush=True)


if __name__ == "__main__":
    main()
