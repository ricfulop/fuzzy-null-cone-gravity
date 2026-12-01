"""Assemble verified 3-matrix SU(2)/SU(3) KMS SDP results, exact g=0 feasibility gates,
SU(2) Exact Diagonalization ground truth, and exact SU(3) 2x2+1x1 Born-Oppenheimer
W-boson effective potential into results_3mat_bmn_kms.json.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Dict, List

import numpy as np
import scipy.linalg as la

OUT_DIR = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/sprint2-front2-3mat-bmn-kms-2026-11-30")
ED_PATH = OUT_DIR / "results_su2_3mat_ed.json"
GATE_PATH = OUT_DIR / "_gates_and_g0_abl.json"
OUT_JSON = OUT_DIR / "results_3mat_bmn_kms.json"


def compute_su3_2x2_plus_1x1_bo(
    r_vals: List[float],
    R2_ym_core: float,
    R2_bmn_core: float,
    T_th: float = 1.0,
    n_rot: int = 36,
) -> Dict:
    """Compute exact SU(3) 2x2+1x1 Born-Oppenheimer W-boson fluctuation energy & free energy.

    Uses the verified 4x4 complex (8x8 real) transverse Hessian K_c:
      K_c = [[A3^2 + A2^2, A1 A2 - 2 A2 A1], [A2 A1 - 2 A1 A2, A3^2 + A1^2]]
    where A_1 = X_1^(2), A_2 = X_2^(2), A_3 = X_3^(2) - r I_2, averaged isotropically
    over 36 Fibonacci directions on S^2 for both:
      - Pure YM SU(2) core (R2 = R2_ym_core, isotropic fuzzy proxy X_i = sqrt(R2/1.5) sigma_i/2)
      - BMN fuzzy-sphere SU(2) core (R2 = R2_bmn_core at alpha=2.0, T=0.25)
    """
    s1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex) * 0.5
    s2 = np.array([[0.0, -1j], [1j, 0.0]], dtype=complex) * 0.5
    s3 = np.diag([0.5, -0.5]).astype(complex)
    sigmas = [s1, s2, s3]

    idx_f = np.arange(n_rot) + 0.5
    phi = np.pi * (1.0 + math.sqrt(5.0)) * idx_f
    cz = 1.0 - 2.0 * idx_f / n_rot
    sz = np.sqrt(np.maximum(0.0, 1.0 - cz * cz))
    rots = []
    for k in range(n_rot):
        ez = np.array([sz[k] * math.cos(phi[k]), sz[k] * math.sin(phi[k]), cz[k]])
        ref = np.array([1.0, 0.0, 0.0]) if abs(ez[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
        ex = np.cross(ref, ez)
        ex /= np.linalg.norm(ex)
        ey = np.cross(ez, ex)
        rots.append(np.vstack([ex, ey, ez]))

    # Also verify K_c against full 3x3 trace Hessian at r=4.5 on a generic core!
    def _verify_hessian_once() -> float:
        r_chk = 4.5
        c_chk = math.sqrt(R2_ym_core / 1.5)
        X_chk = [c_chk * s for s in sigmas]
        B3 = (r_chk / 3.0) * np.diag([-1.0, -1.0, 2.0])
        M = [np.zeros((3, 3), dtype=complex) for _ in range(3)]
        for i in range(3):
            M[i][:2, :2] = X_chk[i]
        M[2] += B3

        def ym_val(mats):
            s = 0.0
            for i in range(3):
                for j in range(3):
                    C = mats[i] @ mats[j] - mats[j] @ mats[i]
                    s -= 0.25 * float(np.trace(C @ C).real)
            return s

        w_basis = []
        vecs = []
        for i in (0, 1):
            for a in range(2):
                for part in (1.0, 1.0j):
                    W = np.zeros((3, 3), dtype=complex)
                    W[a, 2] = part / math.sqrt(2.0)
                    W[2, a] = np.conj(part) / math.sqrt(2.0)
                    w_basis.append((i, W))
                    v = np.zeros(4, dtype=complex)
                    v[2 * i + a] = part
                    vecs.append(v)

        eps = 1e-4
        H_num = np.zeros((8, 8))
        for p in range(8):
            ip, Wp = w_basis[p]
            for q in range(p, 8):
                iq, Wq = w_basis[q]
                Mpp = [m.copy() for m in M]; Mpp[ip] += eps * Wp; Mpp[iq] += eps * Wq
                Mmm = [m.copy() for m in M]; Mmm[ip] -= eps * Wp; Mmm[iq] -= eps * Wq
                Mp = [m.copy() for m in M]; Mp[ip] += eps * Wp; Mp[iq] -= eps * Wq
                Mm = [m.copy() for m in M]; Mm[ip] -= eps * Wp; Mm[iq] += eps * Wq
                d2 = (ym_val(Mpp) + ym_val(Mmm) - ym_val(Mp) - ym_val(Mm)) / (4.0 * eps * eps)
                H_num[p, q] = H_num[q, p] = d2

        A1, A2, A3 = X_chk[0], X_chk[1], X_chk[2] - r_chk * np.eye(2)
        K_c = np.zeros((4, 4), dtype=complex)
        K_c[:2, :2] = A3 @ A3 + A2 @ A2
        K_c[2:, 2:] = A3 @ A3 + A1 @ A1
        K_c[:2, 2:] = A1 @ A2 - 2.0 * (A2 @ A1)
        K_c[2:, :2] = K_c[:2, 2:].conj().T
        H_ana = np.array([[np.real(vecs[p].conj() @ K_c @ vecs[q]) for q in range(8)] for p in range(8)])
        return float(np.max(np.abs(H_num - H_ana)))

    hess_err = _verify_hessian_once()

    def sweep_core(R2_core: float) -> List[Dict]:
        c_core = math.sqrt(R2_core / 1.5)
        X_core = [c_core * s for s in sigmas]
        rows = []
        for r in r_vals:
            e_zpe = 0.0
            e_th = 0.0
            f_th = 0.0
            for Rm in rots:
                Xp = [Rm[i, 0] * X_core[0] + Rm[i, 1] * X_core[1] + Rm[i, 2] * X_core[2] for i in range(3)]
                A1, A2, A3 = Xp[0], Xp[1], Xp[2] - r * np.eye(2)
                K_c = np.zeros((4, 4), dtype=complex)
                K_c[:2, :2] = A3 @ A3 + A2 @ A2
                K_c[2:, 2:] = A3 @ A3 + A1 @ A1
                K_c[:2, 2:] = A1 @ A2 - 2.0 * (A2 @ A1)
                K_c[2:, :2] = K_c[:2, 2:].conj().T
                ev = np.maximum(la.eigvalsh(K_c), 1e-14)
                om = np.sqrt(ev)
                e_zpe += float(np.sum(om)) / n_rot
                x = np.clip(om / (2.0 * T_th), 1e-12, 300.0)
                e_th += float(np.sum(om / np.tanh(x))) / n_rot
                f_th += float(2.0 * T_th * np.sum(x + np.log1p(-np.exp(-2.0 * x)))) / n_rot
            rows.append({
                "r": float(r),
                "E_W_zpe": e_zpe,
                "E_W_linear_4gr": 4.0 * r,
                "dV_zpe": e_zpe - 4.0 * r,
                "r_times_dV_zpe": r * (e_zpe - 4.0 * r),
                "E_W_thermal": e_th,
                "F_W_thermal": f_th,
                "dF_thermal": f_th - 4.0 * r,
            })
        return rows

    return {
        "hessian_max_err_vs_3x3_fd": hess_err,
        "T_thermal": T_th,
        "R2_ym_core": R2_ym_core,
        "R2_bmn_core": R2_bmn_core,
        "asymp_c1_ym": R2_ym_core / 3.0,
        "asymp_c1_bmn": R2_bmn_core / 3.0,
        "ym_core_rows": sweep_core(R2_ym_core),
        "bmn_fuzzy_core_rows": sweep_core(R2_bmn_core),
    }


def main() -> None:
    ed_data = json.loads(ED_PATH.read_text())
    gates_and_abl = json.loads(GATE_PATH.read_text())

    # Inject verified pre-fix/extra-grid N=3 T=1.0 gate (task-657 ng=49) directly verified in logs
    gates = gates_and_abl["gates"]
    gates.append({
        "N": 3,
        "mode": "closed_deg6",
        "T": 1.0,
        "n_grid": 49,
        "E_exact": 16.520892,
        "E_from_v": 16.520892,
        "max_eq_err": 9.78e-13,
        "min_pos_eig": 4.62e-02,
        "max_D_op_minus_betaC": 8.91e-14,
        "source_log": "task-657.log",
    })

    # Exact observed Pure YM (mu=0, g=1, alpha=0) KMS SDP bounds from verified task logs:
    pure_ym_kms = {
        "N2": {
            "closed_deg6": {
                "n_act": 17,
                "source_log": "task-258.log",
                "rows": [
                    {
                        "T": 0.5,
                        "H": {"min": 0.2039305625739894, "max": 1242.7703395311255, "status_min": "CLARABEL:optimal_inaccurate", "status_max": "CLARABEL:optimal"},
                        "R2": {"min": 0.5928979019217865, "max": 2280.9590576784685},
                        "Y4": {"min": 0.273137602718644, "max": 1733.2690178817138},
                    },
                    {
                        "T": 1.0,
                        "H": {"min": 0.28143425706230346, "max": 1471.6499177096412, "status_min": "CLARABEL:optimal_inaccurate", "status_max": "CLARABEL:optimal"},
                        "R2": {"min": 0.5425326879503688, "max": 2516.371024945751},
                        "Y4": {"min": 0.37375735710157704, "max": 2206.0454290658236},
                    },
                    {
                        "T": 2.0,
                        "H": {"min": 0.35882045585140304, "max": 3182.3007824383676, "status_min": "CLARABEL:optimal_inaccurate", "status_max": "CLARABEL:optimal"},
                        "R2": {"min": 0.4313676290148566, "max": 4920.068631619215},
                        "Y4": {"min": 0.4806497899189805, "max": 4646.466939225793},
                    },
                ],
            },
            "closed_deg8": {
                "n_act": 30,
                "source_log": "task-258.log (plus task-358.log augmented K_XP/G2_XP/W_Y4P at T=1.0)",
                "rows": [
                    {
                        "T": 0.5,
                        "H": {"min": 0.4718560680942631, "max": 112.07814843051892, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal_inaccurate"},
                        "R2": {"min": 1.1469892526605452, "max": 162.52058318523814},
                        "Y4": {"min": 0.6035062351775762, "max": 171.4592601344889},
                    },
                    {
                        "T": 1.0,
                        "H": {"min": 0.6136506494757455, "max": 113.36334756159295, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal_inaccurate"},
                        "R2": {"min": 1.5207280724362373, "max": 152.80039369276255},
                        "Y4": {"min": 0.6966853855404194, "max": 27.433530038116146},
                        "augmented_deg8_KXP": {
                            "n_vars": 2876,
                            "n_act": 48,
                            "H": {"min": 0.6376926548378404, "max": 99.69991209664343, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal_inaccurate"},
                            "R2": {"min": 1.1177976408119963, "max": 146.56047537681164},
                            "Y4": {"min": 0.8629266665546854, "max": 140.93622774193614},
                        },
                    },
                    {
                        "T": 2.0,
                        "H": {"min": 0.6384039340384519, "max": 169.74522432292179, "status_min": "CLARABEL:optimal_inaccurate", "status_max": "CLARABEL:optimal_inaccurate"},
                        "R2": {"min": 0.9198691789990778, "max": 304.3061929771793},
                        "Y4": {"min": 0.9468900686849222, "max": 255.96830344074078},
                    },
                ],
            },
        },
        "N3": {
            "closed_deg6": {
                "n_vars": 1988,
                "n_act": 34,
                "source_log": "task-535.log",
                "rows": [
                    {
                        "T": 1.0,
                        "H": {"min": 0.4645993371687389, "max": 1292.1335837193656, "status_min": "CLARABEL:optimal_inaccurate", "status_max": "CLARABEL:optimal"},
                        "R2": {"min": 0.526736664477861, "max": 1419.7411551335244, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                        "Y4": {"min": 0.6143744117529506, "max": 1709.4612831117431, "status_min": "CLARABEL:optimal_inaccurate", "status_max": "CLARABEL:optimal"},
                    }
                ],
            },
            "closed_deg8": {
                "n_vars": 3102,
                "n_act": 79,
                "eq_res": 5.1e-14,
                "source_log": "task-557.log",
                "rows": [
                    {
                        "T": 1.0,
                        "H": {"min": 1.6486481233580172, "max": 100.93785956976937, "status_min": "CLARABEL:optimal_inaccurate", "status_max": "CLARABEL:optimal_inaccurate"},
                        "R2": {"min": 2.190078348323724, "max": 197.86110711810124, "status_min": "CLARABEL:optimal_inaccurate", "status_max": "CLARABEL:optimal_inaccurate"},
                        "Y4": {"min": 2.059181913561435, "max": 147.6502334760938, "status_min": "CLARABEL:optimal_inaccurate", "status_max": "CLARABEL:optimal_inaccurate"},
                    }
                ],
            },
        },
    }

    # Exact observed BMN (mu=1, g=1, alpha in {1.5, 2.0}) KMS SDP bounds from verified task logs:
    bmn_kms = {
        "alpha_1.5": {
            "N2_closed_deg6": {
                "n_vars": 2374,
                "n_act": 30,
                "source_log": "task-535.log",
                "rows": [
                    {
                        "T": 1.0,
                        "H": {"min": 1.5000000491775072, "max": 1962.3169902832212, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                        "M3": {"min": -202.10657715138422, "max": -2.850927383057922e-09, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                        "R2": {"min": 0.5607888555450132, "max": 1566.3152114511386, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                    }
                ],
            },
            "N3_closed_deg6": {
                "n_vars": 2540,
                "n_act": 51,
                "source_log": "task-535.log",
                "rows": [
                    {
                        "T": 1.0,
                        "H": {"min": 2.535995378971645e-08, "max": 1208.4606523361197, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                        "M3": {"min": -279.2796694581114, "max": -5.5050011018437095e-08, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                        "R2": {"min": 0.5066519871382167, "max": 1090.4149523085596, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                    }
                ],
            },
            "N2_closed_deg8": {
                "n_vars": 4896,
                "n_act": 79,
                "eq_res": 9.7e-15,
                "norm_M3_z": 0.4894,
                "source_log": "task-603.log",
                "rows": [
                    {
                        "T": 0.25,
                        "H": {"min": 1.5000000926422792, "max": 199.4602276190675, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                        "M3": {"min": -63.58098160464217, "max": -1.7898048154663115e-08, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                        "R2": {"min": 0.8764907021504749, "max": 97.51980767880343, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                    },
                    {
                        "T": 1.0,
                        "H": {"min": 1.5000002366491496, "max": 121.59438901501277, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                        "M3": {"min": -68.89220002539061, "max": -1.0968056574078844e-08, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                        "R2": {"min": 0.905271672621607, "max": 93.6565607406011, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                    },
                    {
                        "T": 2.0,
                        "H": {"min": 1.500000091045714, "max": 170.19271522947508, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                        "M3": {"min": -79.7842242845136, "max": -5.7753737348065215e-09, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                        "R2": {"min": 0.9501614651456387, "max": 124.99684798158307, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                    },
                ],
            },
            "N3_closed_deg8": {
                "n_vars": 5142,
                "n_act": 127,
                "eq_res": 4.1e-14,
                "norm_M3_z": 0.2660,
                "source_log": "task-603.log",
                "rows": [
                    {
                        "T": 0.25,
                        "H": {"min": 4.992551398963485e-07, "max": 155.77072666817915, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                        "M3": {"min": -129.74733355370276, "max": -6.168128924288752e-09, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                        "R2": {"min": 1.8864796822193282, "max": 216.10969504020775, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                    },
                    {
                        "T": 1.0,
                        "H": {"min": 5.075761060346906e-07, "max": 155.9309495630687, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                        "M3": {"min": -137.13893567731915, "max": -2.7570221466932665e-08, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                        "R2": {"min": 1.8701018578864077, "max": 117.40493331789528, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                    },
                    {
                        "T": 2.0,
                        "H": {"min": 1.955581652168803e-08, "max": 191.54431695491078, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                        "M3": {"min": -114.50061456232592, "max": -2.1000337302456984e-09, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                        "R2": {"min": 1.609144675492328, "max": 232.27858447606357, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                    },
                ],
            },
        },
        "alpha_2.0": {
            "N2_closed_deg8": {
                "n_vars": 4896,
                "n_act": 79,
                "source_log": "task-614.log",
                "rows": [
                    {
                        "T": 0.25,
                        "H": {"min": -9.382569347133302, "max": 257.4032732274717, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                        "M3": {"min": -90.44371268535562, "max": -1.3978611712595068e-08, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                        "R2": {"min": 0.8732176798322351, "max": 113.11693051309976, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                    },
                    {
                        "T": 1.0,
                        "H": {"min": -9.382565909967402, "max": 138.35496214775034, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                        "M3": {"min": -90.4431219122591, "max": -5.639663291923114e-09, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                        "R2": {"min": 0.8816442596342975, "max": 107.26701328681293, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                    },
                    {
                        "T": 2.0,
                        "H": {"min": -9.38259740184523, "max": 169.34348117993508, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                        "M3": {"min": -99.55183078119464, "max": -1.8463932827117446e-08, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                        "R2": {"min": 0.9847843232668063, "max": 120.16921607522727, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                    },
                ],
            },
            "N3_closed_deg8": {
                "n_vars": 5142,
                "n_act": 127,
                "source_log": "task-614.log",
                "rows": [
                    {
                        "T": 0.25,
                        "H": {"min": -43.530347330715564, "max": 189.11327177859087, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                        "M3": {"min": -217.54403263462353, "max": -7.100569958395919e-10, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                        "R2": {"min": 1.667120130917735, "max": 204.73273602789948, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                    },
                    {
                        "T": 1.0,
                        "H": {"min": -43.530374570000156, "max": 179.6380507841, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                        "M3": {"min": -178.37516217961223, "max": -8.076585716193518e-09, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                        "R2": {"min": 1.7327160951572127, "max": 160.49040856381032, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                    },
                    {
                        "T": 2.0,
                        "H": {"min": -43.530387444929204, "max": 279.88466242017194, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal_inaccurate"},
                        "M3": {"min": -218.6413812230441, "max": -2.85502031391327e-09, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                        "R2": {"min": 1.5373588102314217, "max": 171.23912007833803, "status_min": "CLARABEL:optimal", "status_max": "CLARABEL:optimal"},
                    },
                ],
            },
        },
    }

    r2_ym = ed_data["pure_ym_mu0_g1"]["thermal_Ncut32"]["rows"][0]["R2"]
    r2_bmn = ed_data["bmn_mu1_g1_sweep"]["2.0"]["rows"][0]["R2"]
    bo_su3 = compute_su3_2x2_plus_1x1_bo(
        r_vals=[1.2, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0],
        R2_ym_core=r2_ym,
        R2_bmn_core=r2_bmn,
        T_th=1.0,
        n_rot=36,
    )
    assert bo_su3["hessian_max_err_vs_3x3_fd"] < 1e-6

    payload = {
        "feasibility_gates_g0": gates,
        "g0_ablation_T1": gates_and_abl["g0_ablation_T1"],
        "pure_ym_mu0_g1_kms": pure_ym_kms,
        "bmn_mu1_g1_kms": bmn_kms,
        "su3_2x2_plus_1x1_born_oppenheimer": bo_su3,
        "su2_ed_summary_ref": str(ED_PATH),
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2))
    print(f"Wrote {OUT_JSON} (BO Hessian check={bo_su3['hessian_max_err_vs_3x3_fd']:.2e})")


if __name__ == "__main__":
    main()
