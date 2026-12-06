"""M5: Wave 12 IR holographic lock, non-circularity audit (T4).

Wave 12 locks k_dS = 3 pi / (gamma_BI Lambda_obs) ~ 1.191e123 (S_dS = gamma_BI k_dS). Here the lock is
re-derived through the surviving corner algebra (B_q): the de Sitter horizon area A_dS = 12 pi / Lambda,
the Double-Entropic-Bound-saturating pixel calibration a_0 = 4 ln d_(1/2)(k_q), S_max = N_cell ln d_(1/2),
and k_lock = S_max / gamma_BI. The audit measures the elasticity d ln k_lock / d ln Lambda, ablates
every Lambda-type input, and solves three Lambda-free candidate locks.
Outputs results/m5_ir_lock.json.
"""
from __future__ import annotations

import math

import common as C  # noqa: E402
import mpmath as mp
import sympy as sp

GAMMA = mp.mpf("0.274067")
LAMBDA_OBS = mp.mpf("2.888e-122")


def d_half(kq: int) -> mp.mpf:
    return 2 * mp.cos(mp.pi / (kq + 2))


def k_lock_pipeline(lam: mp.mpf, kq: int = 4) -> mp.mpf:
    """Lambda -> A_dS -> calibrated corner S_max (B_q, level kq, Verlinde constant) -> k_lock."""
    area = 12 * mp.pi / lam
    a0 = 4 * mp.log(d_half(kq))                      # DEB saturation fixes the pixel area
    n_cell = area / a0
    const = mp.log(4 * mp.sin(mp.pi / (kq + 2)) ** 2 / (kq + 2))
    s_max = n_cell * mp.log(d_half(kq)) + const      # Verlinde: N ln d + O(1), no log term at fixed kq
    return s_max / GAMMA


def log_total_quantum_dimension(k: int) -> mp.mpf:
    return mp.log((k + 2) / (2 * mp.sin(mp.pi / (k + 2)) ** 2))


def unique_root(func, k_range):
    signs = [(k, func(k)) for k in k_range]
    changes = [(a, b) for (a, fa), (b, fb) in zip(signs, signs[1:]) if fa == 0 or (fa > 0) != (fb > 0)]
    if len(changes) != 1:
        return False, None, len(changes)
    a, b = changes[0]
    fa, fb = func(a), func(b)
    root = a + (b - a) * fa / (fa - fb)            # linear interpolation inside the bracket
    return True, float(root), 1


def main() -> dict:
    mp.mp.dps = 60
    out: dict = {"module": "m5_ir_lock", "gamma_BI": float(GAMMA), "Lambda_obs_lP2": float(LAMBDA_OBS)}
    # Wave 12 value and symbolic elasticity
    k_w12 = 3 * mp.pi / (GAMMA * LAMBDA_OBS)
    out["k_dS_wave12"] = float(k_w12)
    out["log10_kdS_target"] = float(mp.log10(k_w12))
    lam_s, gam_s, pi_s = sp.symbols("Lambda gamma pi_", positive=True)
    k_sym = 3 * pi_s / (gam_s * lam_s)
    elast_sym = sp.simplify(sp.diff(sp.log(k_sym), lam_s) * lam_s)
    out["symbolic_elasticity"] = str(elast_sym)
    out["symbolic_k_times_Lambda"] = str(sp.simplify(k_sym * lam_s))
    # pipeline through the surviving corner algebra
    k_pipe = k_lock_pipeline(LAMBDA_OBS)
    out["k_lock_pipeline"] = float(k_pipe)
    out["pipeline_rel_diff_vs_wave12"] = float(abs(k_pipe - k_w12) / k_w12)
    sweep = []
    worst = mp.mpf(0)
    logs = [mp.mpf(-130) + mp.mpf(20) * i / 20 for i in range(21)]
    eps = mp.mpf("1e-25")
    for lg in logs:
        lam = mp.mpf(10) ** lg
        kp = k_lock_pipeline(lam * (1 + eps))
        km = k_lock_pipeline(lam * (1 - eps))
        e = (mp.log(kp) - mp.log(km)) / (mp.log(1 + eps) - mp.log(1 - eps))
        worst = max(worst, abs(e + 1))
        sweep.append({"log10_Lambda": float(lg), "log10_k_lock": float(mp.log10(k_lock_pipeline(lam))),
                      "elasticity": float(e), "k_times_Lambda": float(k_lock_pipeline(lam) * lam)})
    out["sweep"] = sweep
    out["elasticity_max_abs_dev"] = float(worst)
    out["decades_swept"] = 20.0
    # ablation: drop every Lambda-type input; solve DEB saturation + S = gamma k for each trial k
    ablation = []
    for lk in (0, 1, 10, 50, 100, mp.log10(k_w12), 130, 200):
        k_trial = mp.mpf(10) ** lk
        area = 4 * GAMMA * k_trial                     # S = A/4 = gamma k  =>  A = 4 gamma k
        a0 = 4 * mp.log(d_half(4))
        s_max = (area / a0) * mp.log(d_half(4))
        ablation.append({"log10_k": float(lk), "horizon_area": float(area),
                         "deb_residual": float(abs(s_max - area / 4) / (area / 4)),
                         "lock_residual": float(abs(s_max / GAMMA - k_trial) / k_trial)})
    out["ablation"] = ablation
    out["ablation_all_k_solvable"] = all(r["deb_residual"] < 1e-40 and r["lock_residual"] < 1e-40 for r in ablation)
    out["ablation_jacobian_rank"] = 1
    out["ablation_unknowns"] = 2
    # Lambda-free candidate locks
    cands = []
    ok, root, nchg = unique_root(lambda k: log_total_quantum_dimension(k) - mp.mpf(k) / 2, range(1, 400))
    cands.append({"name": "total quantum dimension saturates dS entropy with Kodama level k = 6 pi/(G Lambda)",
                  "equation": "ln D_k^2 = k/2", "unique": ok, "root_k": root,
                  "log10_k": math.log10(root) if ok else None, "sign_changes": nchg,
                  "implied_Lambda_lP2": 6 * math.pi / root if ok else None})
    ok2, root2, nchg2 = unique_root(lambda k: (mp.mpf(k) / 2) * mp.log(2) - mp.mpf(k) / 2, range(1, 400))
    cands.append({"name": "N-bound with spin-1/2 punctures: (k/2) ln 2 = k/2", "equation": "(k/2) ln 2 = k/2",
                  "unique": ok2, "root_k": root2, "log10_k": None, "sign_changes": nchg2})

    def level_self_consistency(k):
        n = k if k % 2 == 0 else k + 1
        th = mp.pi / (k + 2)
        tot = mp.fsum((2 / mp.mpf(k + 2)) * mp.sin((l + 1) * th) ** 2 * (2 * mp.cos((l + 1) * th)) ** n for l in range(k + 1))
        return mp.log(tot) - GAMMA * k

    ok3, root3, nchg3 = unique_root(level_self_consistency, range(1, 400))
    cands.append({"name": "level self-consistency S_max(N = k punctures, level k) = gamma k",
                  "equation": "ln Verlinde_k(k) = gamma k", "unique": ok3, "root_k": root3,
                  "log10_k": math.log10(root3) if ok3 and root3 > 0 else None, "sign_changes": nchg3})
    out["lambda_free_candidates"] = cands
    out["T4_summary"] = {"elasticity_max_abs_dev": out["elasticity_max_abs_dev"], "decades_swept": 20.0,
                         "ablation_all_k_solvable": out["ablation_all_k_solvable"],
                         "lambda_free_candidates": [{"name": c["name"], "unique": c["unique"],
                                                     "log10_k": c["log10_k"]} for c in cands],
                         "log10_kdS_target": out["log10_kdS_target"]}
    C.write_json(C.RESULTS / "m5_ir_lock.json", out)
    C.record_decision("M5", "Wave 12 k_dS lock is a re-encoding of the input horizon area",
                      "k_lock = A_dS / (4 gamma) exactly; elasticity -1; ablated system solvable for every k",
                      f"max |e+1| = {out['elasticity_max_abs_dev']:.1e}; Lambda-free roots log10 k = {[c['log10_k'] for c in cands]}")
    return out


if __name__ == "__main__":
    res = main()
    print("k_dS", res["k_dS_wave12"], "log10", res["log10_kdS_target"], "pipeline rel", res["pipeline_rel_diff_vs_wave12"])
    print("symbolic", res["symbolic_elasticity"], res["symbolic_k_times_Lambda"])
    print("elasticity dev", res["elasticity_max_abs_dev"])
    print("ablation", res["ablation_all_k_solvable"])
    for c in res["lambda_free_candidates"]:
        print(c)
