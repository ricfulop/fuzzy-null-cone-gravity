#!/usr/bin/env python3
"""W49 mechanism W1: unimodular / WTDiff trace-free gravity vs the C1a-N1 radiative vacuum shifts.

Raw numbers only, exactly on the frozen design_gate.json sections "w1", "constants", "pinned_inputs" and
"result_schemas.w1".  No pass/fail flag and no timing is written; the frozen reducer verdict.py decides.

Parts (each runs in a fresh spawned process and returns a JSON-serialisable dict):
  core    pinned C1a-N1 rungs with their SSB flags and vevs, the inflation benchmark (H_inf, eps_H), the
          reheating grid, the post-inflation rule (post_inflation_rungs) and the trace-anomaly block
  wtdiff  Euclidean momentum-space Fierz-Pauli / TDiff family: source-source amplitudes on 2000 random
          conserved sources (numpy default_rng(4901)), with report-only diagnostics of the Weyl zero mode
  w26     live re-evaluation of the W26-1R2 gate (W43, unchanged) at the two pinned W48 points of the singlet
          benchmark, the five live negative controls, and the differences from the pinned W48 records

API (shared by the lane's modules): MECHANISM, RESULTS_NAME, parts(mode), run_part(part, mode, progress),
assemble(part_results, mode), run(mode, progress).
"""
from __future__ import annotations

import argparse
import functools
import importlib.util
import math
import sys
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True

import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from lane_common import C, GATE, H0_PLANCK, MP, REPO, RHO_L, dumps_strict, load_pinned_json, omega_r, pinned_path  # noqa: E402

MECHANISM = "w1"
RESULTS_NAME = "w1_unimodular.json"
G1 = GATE["w1"]
PARTS = ("core", "wtdiff", "w26")
CORE_KEYS = ("w48_m3", "w48_m2")
W26_KEYS = ("w48_pillar_m2_py", "w48_cosmo_rge_py", "w43_gate_py", "w43_gate_bounds", "w47_results", "w48_m2",
            "w48_m3")
SM_NB, SM_NF = 28, 90          # SM bosonic and fermionic dof behind g_star = 106.75
FLRW_LNA = (-35.0, 5.0, 40001)  # dense ln a grid of the conservation control
QCD_CONDENSATE_GeV4 = 0.012     # SVZ <(alpha_s/pi) G^2>


def _sha_inputs(keys) -> dict:
    """SHA-256 of each pinned input; pinned_path raises when a file differs from the frozen hash."""
    out = {}
    for key in keys:
        pinned_path(key)
        out[key] = GATE["pinned_inputs"][key]["sha256"]
    return out


# ---------------------------------------------------------------------------------------------------------
# pinned W48 records
# ---------------------------------------------------------------------------------------------------------
@functools.lru_cache(maxsize=1)
def _m3() -> dict:
    return load_pinned_json("w48_m3")[G1["architecture_key"]]


@functools.lru_cache(maxsize=1)
def _m2() -> dict:
    return load_pinned_json("w48_m2")


def benchmark() -> dict:
    return _m2()["architectures"]["C1a_N1_unbroken_Z3lep"]["benchmarks"]["singlet_valley_unitarity_safe"]


def slow_roll() -> dict:
    return benchmark()["observables_by_Nstar"]["55"]["slow_roll"]


def rung_vev(spec: dict, scale: float):
    """vev_rule of the frozen ssb_table: fixed, M_S/sqrt(2 lambda_S), rung_scale or none (null)."""
    rule = spec["vev_rule"]
    if rule == "fixed":
        return float(spec["vev_GeV"])
    if rule == "M_S/sqrt(2 lambda_S)":
        return G1["M_S_GeV"] / math.sqrt(2.0 * G1["lambda_S"])
    if rule == "rung_scale":
        return float(scale)
    if rule == "none":
        return None
    raise ValueError(f"unknown vev rule {rule}")


def rung_records() -> list:
    """One record per pinned m3 rung, in pinned order; the four delta_rho_* components are copied verbatim."""
    comps = list(G1["leak_components"]) + list(G1["decoupled_components"])
    out = []
    for r in _m3()["rungs"]:
        spec = G1["ssb_table"][r["name"]]
        rec = {"name": r["name"], "scale_GeV": float(r["scale_GeV"]), "ssb": bool(spec["ssb"]),
               "vev_GeV": rung_vev(spec, r["scale_GeV"])}
        rec.update({k: float(r[k]) for k in comps})
        out.append(rec)
    return out


def h_inf() -> float:
    return float(slow_roll()["H_inf_GeV"])


def post_inflation_rungs(T_rh: float, rungs=None, H_inf=None) -> list:
    """Names of the rungs whose vacuum jump happens after the initial-data surface, in pinned order.

    Frozen rule (design_gate.json w1.post_inflation_rule): ssb and (vev < H_inf/(2 pi) or vev < T_rh).
    """
    rungs = rung_records() if rungs is None else rungs
    hds = (h_inf() if H_inf is None else float(H_inf)) / (2.0 * math.pi)
    return [r["name"] for r in rungs if r["ssb"] and r["vev_GeV"] is not None
            and (r["vev_GeV"] < hds or r["vev_GeV"] < T_rh)]


def leak_components_sum(rec: dict) -> float:
    return sum(float(rec[k]) for k in G1["leak_components"])


def g_star_uv() -> dict:
    """g_star = n_B_uv + (7/8) n_F_uv of the pinned spectrum, and the 106.75 + desert-dof decomposition."""
    m3 = _m3()
    nb, nf = int(m3["n_B_uv"]), int(m3["n_F_uv"])
    g = Fraction(nb) + Fraction(7, 8) * nf
    sm = Fraction(SM_NB) + Fraction(7, 8) * SM_NF
    desert = Fraction(nb - SM_NB) + Fraction(7, 8) * (nf - SM_NF)
    return {"n_B_uv": nb, "n_F_uv": nf, "g_star": float(g), "g_star_SM": float(sm), "desert_dof": float(desert),
            "desert_bosonic_dof": nb - SM_NB, "desert_fermionic_dof": nf - SM_NF,
            "g_star_minus_SM_plus_desert": float(g - (sm + desert))}


def t_rh_max() -> float:
    """Instant reheating T = (90/(pi^2 g_star))^(1/4) sqrt(H_inf M_P) with the pinned C1a-N1 g_star."""
    g = g_star_uv()["g_star"]
    return (90.0 / (math.pi ** 2 * g)) ** 0.25 * math.sqrt(h_inf() * MP)


def t_rh_grid() -> list:
    tg = G1["T_rh_grid"]
    n, lo, hi = int(tg["n"]), float(tg["min_GeV"]), t_rh_max()
    grid = [lo * (hi / lo) ** (i / (n - 1)) for i in range(n)]
    grid[0], grid[-1] = lo, hi
    return grid


# ---------------------------------------------------------------------------------------------------------
# trace anomaly
# ---------------------------------------------------------------------------------------------------------
def anomaly_fraction(counts: dict, kind: str) -> Fraction:
    """c = (N_s + 6 N_D + 12 N_v)/120 and a = (N_s + 11 N_D + 62 N_v)/360."""
    ns, nd, nv = counts["N_s"], counts["N_D"], counts["N_v"]
    if kind == "c":
        return Fraction(ns + 6 * nd + 12 * nv, 120)
    return Fraction(ns + 11 * nd + 62 * nv, 360)


def _flrw_e2(x, om: float, orr: float):
    """E^2 = H^2/H0^2 on flat radiation + matter + Lambda, x = ln a (accepts complex x)."""
    ol = 1.0 - om - orr
    return orr * np.exp(-4.0 * x) + om * np.exp(-3.0 * x) + ol


def flrw_conservation(om: float, orr: float, lna=FLRW_LNA) -> dict:
    """Max relative mismatch between the trace of the conserved anomaly fluid and -(a/(16 pi^2)) E_4.

    Units a/(16 pi^2) = 1 and H0 = 1.  rho_anom = 3 a H^4/(8 pi^2) -> 6 E^4.  p = -rho - rho_dot/(3 H)
    = -rho - (d rho/d ln a)/3 with d rho/d ln a from a complex-step derivative of rho(ln a) along the
    background (independent of the Friedmann Hdot).  E_4 = 24 H^2 (Hdot + H^2) with the analytic Friedmann
    Hdot = -(1/2) sum_i Omega_i (1 + w_i) a^(-3(1 + w_i)).  The relative residual is
    |(-rho + 3 p) - (-E_4)| / |E_4| on the dense grid; a central finite difference (step 1e-4) is reported too.
    """
    x = np.linspace(lna[0], lna[1], int(lna[2]))
    e2 = _flrw_e2(x, om, orr)
    hdot = -2.0 * orr * np.exp(-4.0 * x) - 1.5 * om * np.exp(-3.0 * x)
    e4 = 24.0 * e2 * (hdot + e2)
    rho = 6.0 * e2 ** 2
    hstep = 1e-20
    drho_cs = np.imag(6.0 * _flrw_e2(x + 1j * hstep, om, orr) ** 2) / hstep
    trace_cs = -4.0 * rho - drho_cs
    fd = 1e-4
    drho_fd = (6.0 * _flrw_e2(x + fd, om, orr) ** 2 - 6.0 * _flrw_e2(x - fd, om, orr) ** 2) / (2.0 * fd)
    trace_fd = -4.0 * rho - drho_fd
    rel_cs = np.abs(trace_cs + e4) / np.abs(e4)
    rel_fd = np.abs(trace_fd + e4) / np.abs(e4)
    closest = np.abs(hdot + e2) / e2
    i_min = int(np.argmin(closest))
    return {"max_rel_residual_complex_step": float(rel_cs.max()), "max_rel_residual_central_fd": float(rel_fd.max()),
            "lna_min": float(x[0]), "lna_max": float(x[-1]), "n_points": int(x.size),
            "min_abs_qdot_over_H2_on_grid": float(closest[i_min]), "lna_at_min": float(x[i_min])}


def anomaly_block() -> dict:
    an = G1["anomaly"]
    fr = {"c_SM48": anomaly_fraction(an["SM48"], "c"), "a_SM48": anomaly_fraction(an["SM48"], "a"),
          "c_UV": anomaly_fraction(an["C1a_N1_UV"], "c"), "a_UV": anomaly_fraction(an["C1a_N1_UV"], "a")}
    a_max = max(fr["a_SM48"], fr["a_UV"])
    h = C["planck2018_h"]
    om, orr = C["planck2018_omega_m"], omega_r(h)
    h0 = H0_PLANCK
    hdot_plus_h2_today = h0 ** 2 * (1.0 - 1.5 * om - 2.0 * orr)
    e4_today = 24.0 * h0 ** 2 * hdot_plus_h2_today

    def t_anom(a: Fraction, e4: float) -> float:
        return -(float(a) / (16.0 * math.pi ** 2)) * e4

    sr = slow_roll()
    hi, eps = float(sr["H_inf_GeV"]), float(sr["eps_H"])
    e4_inf = 24.0 * hi ** 2 * (hi ** 2 - eps * hi ** 2)
    flrw = flrw_conservation(om, orr)
    out = {k: [v.numerator, v.denominator] for k, v in fr.items()}
    out.update({
        "a_max": [a_max.numerator, a_max.denominator],
        "E4_today_GeV4": e4_today,
        "T_anom_today_GeV4": t_anom(a_max, e4_today),
        "T_anom_today_a_SM48_GeV4": t_anom(fr["a_SM48"], e4_today),
        "T_anom_today_a_UV_GeV4": t_anom(fr["a_UV"], e4_today),
        "T_anom_end_inflation_GeV4": t_anom(a_max, e4_inf),
        "rho_crit_end_inflation_GeV4": 3.0 * hi ** 2 * MP ** 2,
        "flrw_conservation_rel_residual": flrw["max_rel_residual_complex_step"],
        "flrw_conservation_detail": flrw,
        "qcd_vacuum_energy_GeV4": -(9.0 / 32.0) * QCD_CONDENSATE_GeV4,
    })
    out["T_anom_end_inflation_over_rho_crit"] = out["T_anom_end_inflation_GeV4"] / out["rho_crit_end_inflation_GeV4"]
    out["T_anom_today_over_4rhoL"] = out["T_anom_today_GeV4"] / (4.0 * RHO_L)
    return out


def core_part(progress=print) -> dict:
    inputs = _sha_inputs(CORE_KEYS)
    m3 = _m3()
    sr = slow_roll()
    rungs = rung_records()
    gs = g_star_uv()
    grid = t_rh_grid()
    hds = h_inf() / (2.0 * math.pi)
    by_name = {r["name"]: r for r in rungs}
    per_t = []
    for t in grid:
        post = post_inflation_rungs(t, rungs)
        leak = sum(leak_components_sum(by_name[n]) for n in post)
        two = sum(by_name[n]["delta_rho_2loop_GeV4"] for n in post)
        per_t.append({"T_rh_GeV": t, "post": post, "leak_GeV4": leak, "radiative_2loop_GeV4": two,
                      "leak_log10_over_rhoL": math.log10(abs(leak) / RHO_L) if leak else None})
    last = per_t[-1]
    an = anomaly_block()
    if progress is not None:
        progress(f"w1 core: g_star {gs['g_star']} T_rh,max {grid[-1]:.6e} GeV post {last['post']} "
                 f"leak log10 {last['leak_log10_over_rhoL']:.4f} FLRW residual {an['flrw_conservation_rel_residual']:.3e}")
    return {
        "inputs": inputs,
        "rho_Lambda_obs_GeV4": RHO_L,
        "gr_overshoot_MP_log10": float(m3["totals"]["uv_MP_tuning_digits"]),
        "H_inf_GeV": float(sr["H_inf_GeV"]),
        "eps_H": float(sr["eps_H"]),
        "H_inf_over_2pi_GeV": hds,
        "g_star_check": gs,
        "T_rh_max_GeV": grid[-1],
        "T_rh_grid_GeV": grid,
        "rungs": rungs,
        "leak_by_T_rh": per_t,
        "decades_decoupled_at_T_rh_max": float(m3["totals"]["uv_MP_tuning_digits"]) - last["leak_log10_over_rhoL"],
        "anomaly": an,
    }


# ---------------------------------------------------------------------------------------------------------
# WTDiff source-source amplitudes
# ---------------------------------------------------------------------------------------------------------
def sym_basis() -> np.ndarray:
    """Orthonormal basis of symmetric 4x4 matrices: E_mm and (E_mn + E_nm)/sqrt(2), m < n (Frobenius)."""
    out = []
    for m in range(4):
        e = np.zeros((4, 4))
        e[m, m] = 1.0
        out.append(e)
    for m in range(4):
        for n in range(m + 1, 4):
            e = np.zeros((4, 4))
            e[m, n] = e[n, m] = 1.0 / math.sqrt(2.0)
            out.append(e)
    return np.array(out)


BASIS = sym_basis()
ETA_HAT = np.einsum("aij,ij->a", BASIS, np.eye(4)) / 2.0   # normalised identity (Weyl direction), |I| = 2


def coords(h: np.ndarray) -> np.ndarray:
    return np.einsum("aij,ij->a", BASIS, h)


def kinetic_matrix(k: np.ndarray, beta: float, gamma: float, delta: float) -> np.ndarray:
    """K of the Euclidean family in the orthonormal 10-dim basis.

    CONVENTION: L = 1/4 k^2 h.h - beta/2 (k.h)^2 + gamma/2 (k.h.k) h - delta/4 k^2 h^2 = (1/4) h^T K h, so K is
    the matrix of the bracket k^2 h.h - 2 beta (k.h)^2 + 2 gamma (k.h.k) h - delta k^2 h^2, i.e. the linear map
    K h = k^2 h - beta (k k^T h + h k k^T) + gamma (k k^T tr h + (k.h.k) 1) - delta k^2 (tr h) 1.  With this
    convention A = T'.K^+.T = (T'.T - T' T/2)/k^2 holds exactly for (1, 1, 1) and conserved sources.  With the
    Hessian convention (L = 1/2 h^T H h, H = K/2) every amplitude doubles (reported as a control).
    """
    k2 = float(k @ k)
    kk = np.outer(k, k)
    tr = np.trace(BASIS, axis1=1, axis2=2)
    khk = np.einsum("i,aij,j->a", k, BASIS, k)
    kb = (k2 * BASIS - beta * (np.einsum("ij,ajk->aik", kk, BASIS) + np.einsum("aij,jk->aik", BASIS, kk))
          + gamma * (tr[:, None, None] * kk[None] + khk[:, None, None] * np.eye(4)[None])
          - delta * k2 * tr[:, None, None] * np.eye(4)[None])
    return np.einsum("aij,bij->ab", BASIS, kb)


def lagrangian(h: np.ndarray, k: np.ndarray, beta: float, gamma: float, delta: float) -> float:
    """The literal frozen Lagrangian on a symmetric 4x4 h."""
    k2 = float(k @ k)
    hk = h @ k
    tr = float(np.trace(h))
    return (0.25 * k2 * float(np.sum(h * h)) - 0.5 * beta * float(hk @ hk) + 0.5 * gamma * float(k @ h @ k) * tr
            - 0.25 * delta * k2 * tr * tr)


def lagrangian_hessian(k: np.ndarray, fam) -> np.ndarray:
    """H_ab = d^2 L/dx_a dx_b by polarisation of the literal L (exact for a quadratic form)."""
    lv = [lagrangian(BASIS[a], k, *fam) for a in range(10)]
    hm = np.empty((10, 10))
    for a in range(10):
        hm[a, a] = 2.0 * lv[a]
        for b in range(a + 1, 10):
            hm[a, b] = hm[b, a] = lagrangian(BASIS[a] + BASIS[b], k, *fam) - lv[a] - lv[b]
    return hm


def pinv_sym(m: np.ndarray, cut: float = 1e-9):
    """Moore-Penrose pseudo-inverse of a symmetric matrix by eigh; |eigenvalue| < cut*max are zero modes."""
    w, v = np.linalg.eigh(m)
    keep = np.abs(w) > cut * np.abs(w).max()
    return (v[:, keep] / w[keep]) @ v[:, keep].T, int((~keep).sum())


def _stats(x) -> dict:
    x = np.asarray(x, dtype=float)
    return {"min": float(x.min()), "median": float(np.median(x)), "max": float(x.max())}


def wtdiff_part(progress=print) -> dict:
    """Sampling (one draw sequence of default_rng(4901), in this order per sample): k = normal(4);
    S = normal((4, 4)); S' = normal((4, 4)); T = P sym(S) P, T' = P sym(S') P with P = 1 - k k^T/k^2."""
    wt = G1["wtdiff"]
    fams = {"GR_FP": tuple(wt["GR_FP"]), "WTDiff_n4": tuple(wt["WTDiff_n4"]),
            "wrong_coefficient_control": tuple(wt["wrong_coefficient_control"]),
            "beta_gamma_breaking_control": (1.0, 0.6, 0.375)}
    n = int(wt["n_samples"])
    rng = np.random.default_rng(int(wt["rng_seed"]))
    rec = {k: [] for k in ("gr", "gr_hessian", "wtdiff", "wrong_tl", "wrong_full", "break_tl", "conserv")}
    weyl = {f: [] for f in fams}
    zero = {f: [] for f in fams}
    kmat_vs_l = 0.0
    for _ in range(n):
        k = rng.standard_normal(4)
        s1 = rng.standard_normal((4, 4))
        s2 = rng.standard_normal((4, 4))
        k2 = float(k @ k)
        p = np.eye(4) - np.outer(k, k) / k2
        t1 = p @ (0.5 * (s1 + s1.T)) @ p
        t2 = p @ (0.5 * (s2 + s2.T)) @ p
        rec["conserv"].append(max(np.abs(t1 @ k).max(), np.abs(t2 @ k).max()) / max(np.abs(t1).max(), np.abs(t2).max()))
        a_gr = (float(np.sum(t2 * t1)) - float(np.trace(t2)) * float(np.trace(t1)) / 2.0) / k2
        x1, x2 = coords(t1), coords(t2)
        y1 = coords(t1 - np.trace(t1) * np.eye(4) / 4.0)
        y2 = coords(t2 - np.trace(t2) * np.eye(4) / 4.0)
        kinv = {}
        for name, fam in fams.items():
            km = kinetic_matrix(k, *fam)
            kinv[name], nz = pinv_sym(km)
            zero[name].append(nz)
            weyl[name].append(float(np.linalg.norm(km @ ETA_HAT) / np.linalg.norm(km, 2)))
            if name == "GR_FP":
                hm = lagrangian_hessian(k, fam)
                kmat_vs_l = max(kmat_vs_l, float(np.abs(km - 2.0 * hm).max() / np.abs(km).max()))
                hinv, _ = pinv_sym(hm)
                rec["gr_hessian"].append(abs(x2 @ hinv @ x1 - a_gr) / abs(a_gr))
        rec["gr"].append(abs(x2 @ kinv["GR_FP"] @ x1 - a_gr) / abs(a_gr))
        rec["wtdiff"].append(abs(y2 @ kinv["WTDiff_n4"] @ y1 - a_gr) / abs(a_gr))
        rec["wrong_tl"].append(abs(y2 @ kinv["wrong_coefficient_control"] @ y1 - a_gr) / abs(a_gr))
        rec["wrong_full"].append(abs(x2 @ kinv["wrong_coefficient_control"] @ x1 - a_gr) / abs(a_gr))
        rec["break_tl"].append(abs(y2 @ kinv["beta_gamma_breaking_control"] @ y1 - a_gr) / abs(a_gr))
    out = {
        "n_samples": n,
        "max_rel_dev_wtdiff_vs_gr": float(max(rec["wtdiff"])),
        "gr_control_max_rel_dev": float(max(rec["gr"])),
        "wrong_coefficient_min_rel_dev": float(min(rec["wrong_tl"])),
        # report-only diagnostics (the reducer ignores them)
        "wrong_coefficient_traceless_max_rel_dev": float(max(rec["wrong_tl"])),
        "wrong_coefficient_full_coupling_min_rel_dev": float(min(rec["wrong_full"])),
        "wrong_coefficient_full_coupling_median_rel_dev": float(np.median(rec["wrong_full"])),
        "wrong_coefficient_full_coupling_max_rel_dev": float(max(rec["wrong_full"])),
        "beta_gamma_breaking_control": {"family": list(fams["beta_gamma_breaking_control"]),
                                        "traceless_coupling_rel_dev": _stats(rec["break_tl"])},
        "gr_control_hessian_convention_max_rel_dev": float(max(rec["gr_hessian"])),
        "gr_control_hessian_convention_min_rel_dev": float(min(rec["gr_hessian"])),
        "kinetic_matrix_vs_2x_lagrangian_hessian_max_rel_dev": kmat_vs_l,
        "source_conservation_max_rel_residual": float(max(rec["conserv"])),
        "weyl_zero_mode_residual": {f: {"min": float(min(v)), "max": float(max(v))} for f, v in weyl.items()},
        "zero_mode_count": {f: {"min": int(min(v)), "max": int(max(v))} for f, v in zero.items()},
        "zero_mode_cut_rel": 1e-9,
        "families": {f: list(v) for f, v in fams.items()},
    }
    if progress is not None:
        progress(f"w1 wtdiff: GR {out['gr_control_max_rel_dev']:.3e} WTDiff {out['max_rel_dev_wtdiff_vs_gr']:.3e} "
                 f"wrong(traceless) min {out['wrong_coefficient_min_rel_dev']:.3e} "
                 f"wrong(full) min {out['wrong_coefficient_full_coupling_min_rel_dev']:.3e}")
    return {"wtdiff": out}


# ---------------------------------------------------------------------------------------------------------
# live W26-1R2 gate at the pinned W48 points
# ---------------------------------------------------------------------------------------------------------
def _load_w48_modules():
    """Import the pinned W48 pillar_m2.py (which imports cosmo_rge from its own directory) read-only."""
    for key in W26_KEYS:
        pinned_path(key)
    w48dir = pinned_path("w48_pillar_m2_py").parent
    sys.dont_write_bytecode = True
    if str(w48dir) not in sys.path:
        sys.path.insert(0, str(w48dir))
    spec = importlib.util.spec_from_file_location("w49_readonly_w48_pillar_m2", pinned_path("w48_pillar_m2_py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    rge = sys.modules["cosmo_rge"]
    if Path(rge.__file__).resolve() != pinned_path("w48_cosmo_rge_py").resolve():
        raise RuntimeError("cosmo_rge was not imported from the pinned W48 file")
    return mod, rge


def _f(x):
    return None if x is None else float(x)


def w26_part(progress=print) -> dict:
    inputs = _sha_inputs(W26_KEYS)
    pm2, rge = _load_w48_modules()
    gate, bounds, gate_sha = pm2.load_w26_1r2_gate()
    if gate_sha != GATE["pinned_inputs"]["w43_gate_py"]["sha256"]:
        raise RuntimeError("live W43 gate differs from the pinned uv_eft_gate.py")
    if bounds["sha256"] != GATE["pinned_inputs"]["w43_gate_bounds"]["sha256"]:
        raise RuntimeError("live W43 bounds differ from the pinned gate_bounds.json")
    w47 = rge.load_w47_baselines()
    uv = w47["clean_uv_baselines"]
    alpha_u = float(w47["C1a_N1"]["alpha_U"])
    bench = benchmark()
    lhs = float(bench["lambda_HS_init"])
    points, diffs = [], []
    status_mismatch = 0
    for key in ("w261r2_live_at_min_Luni_MU", "w261r2_live_at_min_Luni_SMG"):
        pinned = bench[key]
        m_eff = float(pinned["M_eff_GeV"])
        live = pm2.score_inflation_point_w261r2(gate, bounds, uv, "C1a_N1", m_eff, alpha_u, lhs)
        bl = {}
        for name, r in live["by_uv_baseline"].items():
            rec = {"status_dimless": r["status_dimless"], "status_phys": r["status_phys"],
                   "min_single_margin": _f(r["min_single_margin"]), "min_coupled_margin": _f(r["min_coupled_margin"]),
                   "dual_unit_max_rel_diff": _f(r["dual_unit_max_rel_diff"])}
            pr = pinned["by_uv_baseline"][name]
            status_mismatch += int(rec["status_dimless"] != pr["status_dimless"]) + int(rec["status_phys"] != pr["status_phys"])
            for m in ("min_single_margin", "min_coupled_margin"):
                d = abs(rec[m] - float(pr[m]))
                diffs.append((d, d / abs(float(pr[m]))))
            bl[name] = rec
        points.append({"key": key, "M_eff_GeV": m_eff, "baselines": bl})
        if progress is not None:
            progress(f"w1 w26 {key}: " + ", ".join(f"{n} {b['status_dimless']}/{b['status_phys']} "
                                                    f"{b['min_single_margin']:.6f}/{b['min_coupled_margin']:.6f}"
                                                    for n, b in bl.items()))
    nc_live = pm2.run_w261r2_negative_controls(gate, bounds, uv["mech_b_sm48_pole_free"])
    nc = {name: c["status"] for name, c in nc_live["controls"].items()}
    nc_pinned = {name: c["status"] for name, c in _m2()["negative_controls"]["controls"].items()}
    nc_mismatch = sum(int(nc.get(k) != v) for k, v in nc_pinned.items()) + len(set(nc) ^ set(nc_pinned))
    if progress is not None:
        progress(f"w1 w26 negative controls: {nc}")
    return {"inputs": inputs, "w26": {
        "points": points,
        "negative_controls": nc,
        "alpha_U": alpha_u,
        "lambda_HS_init": lhs,
        "gate_sha256": gate_sha,
        "bounds_sha256": bounds["sha256"],
        "max_abs_margin_diff_vs_w48": max(d[0] for d in diffs),
        "max_rel_margin_diff_vs_w48": max(d[1] for d in diffs),
        "status_mismatches_vs_w48": status_mismatch,
        "negative_control_mismatches_vs_w48": nc_mismatch,
    }}


# ---------------------------------------------------------------------------------------------------------
# module interface
# ---------------------------------------------------------------------------------------------------------
def parts(mode: str = "full") -> list:
    if mode not in ("full", "smoke"):
        raise ValueError(mode)
    return list(PARTS)


def run_part(part: str, mode: str = "full", progress=print) -> dict:
    if mode not in ("full", "smoke"):
        raise ValueError(mode)
    if part == "core":
        return core_part(progress)
    if part == "wtdiff":
        return wtdiff_part(progress)
    if part == "w26":
        return w26_part(progress)
    raise ValueError(f"unknown part {part}")


def assemble(part_results: dict, mode: str = "full") -> dict:
    if set(part_results) != set(parts(mode)):
        raise ValueError(f"w1 parts {sorted(part_results)} differ from {parts(mode)}")
    out = {"mechanism": MECHANISM, "schema_version": 1, "inputs": {}}
    for part in parts(mode):
        res = dict(part_results[part])
        out["inputs"].update(res.pop("inputs", {}))
        for key, val in res.items():
            if key in out:
                raise ValueError(f"w1 key {key} produced twice")
            out[key] = val
    return out


def run(mode: str = "full", progress=print) -> dict:
    return assemble({p: run_part(p, mode, progress) for p in parts(mode)}, mode)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--mode", choices=("full", "smoke"), default="full")
    ap.add_argument("--out", required=True, help="output JSON path (outside the repository)")
    args = ap.parse_args(argv)
    out_path = Path(args.out).resolve()
    if REPO.resolve() in out_path.parents:
        raise SystemExit("write local outputs outside the repository")
    text = dumps_strict(run(args.mode))
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(text, encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
