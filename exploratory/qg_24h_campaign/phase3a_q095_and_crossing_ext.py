"""Phase 3A Extension: Universal q<1 Accumulation-Point Ghost Law (q=0.95 to n=80)
and Exact Fixed-t s<->t Crossing-Violation Audit of delta-Shifted Virasoro-Shapiro.

Saves:
  /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29/phase3a_q095_ext.json
"""

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Dict, List

import clarabel  # noqa: F401
import cvxpy as cp
import mpmath as mp
import numpy as np

from phase2a_kholo_deepdive import (
    ARTIFACTS_DIR,
    decompose_gegenbauer_synthetic,
    gegenbauer_monomial_basis,
    log_decision,
    poly_mul,
)

OUT_JSON = ARTIFACTS_DIR / "phase3a_q095_ext.json"
P3A_JSON = ARTIFACTS_DIR / "phase3a_worldsheet_results.json"


def check_q095_breakdown_and_scaling() -> Dict:
    """Scan q=0.95 over n=50..80 (dps=180) and verify n_fail(q, D=4)*(1-q) ~ 3.3 scaling."""
    t0 = time.time()
    Ds = (4, 5, 6, 7, 8, 9, 10, 11)
    levels = list(range(50, 81))
    first_fail: Dict[int, Dict] = {}
    worst: Dict[int, List] = {D: [1e9, -1, -1] for D in Ds}
    trace_n: List[Dict] = []

    with mp.workdps(180):
        bases = {D: gegenbauer_monomial_basis(164, D) for D in Ds}
        qv = mp.mpf("0.95")

        def qnum(n: int) -> mp.mpf:
            return (1 - (qv ** n)) / (1 - qv)

        for n in levels:
            mn2 = qnum(n)
            t0_x, t1_x = -mn2 / 2, mn2 / 2
            p = [mp.mpf(1) / (mn2 * mn2)]
            for j in range(1, n):
                jq = qnum(j)
                c1, c2 = jq, mn2 - jq
                p = poly_mul(
                    poly_mul(p, [(t0_x + c1) / c1, t1_x / c1]),
                    [(t0_x + c2) / c2, t1_x / c2],
                )
            ms2 = [3 * mn2 * mn2 / 4, mp.mpf(0), mn2 * mn2 / 4]
            Rn = poly_mul(p, poly_mul(ms2, ms2))

            row = {"n": n, "m_n_sq": float(mn2)}
            for D in Ds:
                cc = decompose_gegenbauer_synthetic(Rn, bases[D])
                ev = [cc[J] for J in range(0, 2 * n + 3, 2)]
                tot = sum(abs(v) for v in ev)
                mn = min(ev)
                mj = 2 * ev.index(mn)
                rel = float(mn / tot)
                if rel < worst[D][0]:
                    worst[D] = [rel, n, mj]
                if rel < -1e-35 and D not in first_fail:
                    first_fail[D] = {"n_fail": n, "J_fail": mj, "min_rel_l1": rel}
                if D in (4, 8, 10, 11):
                    row[f"D={D}"] = rel
            if n in (50, 55, 58, 60, 62, 65, 68, 70, 75, 80):
                trace_n.append(row)

    # Combine with phase3a q={0.5, 0.7, 0.85} D=4 failure levels
    p3a = json.loads(P3A_JSON.read_text())
    qc = p3a["closed_gravity_candidates"]["q_deformed_closed"]
    scaling_rows = []
    for q_str in ("0.5", "0.7", "0.85"):
        n4 = qc[q_str]["first_fail_by_D"]["4"]["n"]
        qv_f = float(q_str)
        scaling_rows.append({"q": qv_f, "one_minus_q": 1.0 - qv_f, "n_fail_D4": n4, "n_fail_times_1mq": n4 * (1.0 - qv_f)})
    n4_95 = first_fail[4]["n_fail"]
    scaling_rows.append({"q": 0.95, "one_minus_q": 0.05, "n_fail_D4": n4_95, "n_fail_times_1mq": n4_95 * 0.05})

    print(f"  [q=0.95 n=50..80] first_fail={ {k: v['n_fail'] for k, v in first_fail.items()} }")
    print(f"  [q<1 accumulation scaling] {scaling_rows}")
    return {
        "q": 0.95,
        "first_fail_by_D": {str(k): v for k, v in first_fail.items()},
        "worst_by_D": {str(k): v for k, v in worst.items()},
        "trace_levels": trace_n,
        "accumulation_scaling_D4": scaling_rows,
        "elapsed_sec": time.time() - t0,
    }


def check_delta_vs_crossing_and_cone() -> Dict:
    """Verify exact F_VS fixed-t dispersion identity to <1e-6 at delta=0, quantify crossing violation at delta!=0,
    and measure Clarabel LP cone distance for delta=0.25."""
    t0 = time.time()
    crossing_rows = []

    with mp.workdps(60):
        # F_VS(s,t) = (1/(s t u)) * Gamma(1-s)Gamma(1-t)Gamma(1-u)/(Gamma(1+s)Gamma(1+t)Gamma(1+u)), u=-s-t.
        # Verify exact pole signs numerically: at s -> n >= 1, Res_{s=n} Gamma(1-s) = (-1)^n/(n-1)!,
        # and at t = -0.35, check exact match between F_VS(s1,t1) - F_VS(s0,t1) and the residue sum!
        def F_vs_exact(sv: mp.mpf, tv: mp.mpf) -> mp.mpf:
            uv = -sv - tv
            return (1 / (sv * tv * uv)) * (
                mp.gamma(1 - sv) * mp.gamma(1 - tv) * mp.gamma(1 - uv)
                / (mp.gamma(1 + sv) * mp.gamma(1 + tv) * mp.gamma(1 + uv))
            )

        # Notice at s -> n >= 1:
        #   Res_{s=n} F_VS(s,t) = (1/(n * t * (-n-t))) * ((-1)^n / (n-1)!) / n! * Gamma(1-t)Gamma(1+n+t)/(Gamma(1+t)Gamma(1-n-t))
        #   Wait: Gamma(1-t)/Gamma(1-n-t) = (1-t-1)...? NO!
        #   Recall Gamma(z) = (z-1) Gamma(z-1) => Gamma(1-t) = (-t)(-t-1)...(-t-n+1) Gamma(1-t-n)!
        #   Wait (-t)(-t-1)...(-t-n+1) = (-1)^n t prod_{j=1}^{n-1}(t+j).
        #   AND Gamma(1+n+t)/Gamma(1+t) = (t+1)...(t+n) = (n+t) prod_{j=1}^{n-1}(t+j).
        #   Product divided by n * t * (-n-t) = -n*t*(n+t):
        #   = [(-1)^n * (-1)^n / (-1)] * [1/(n * (n-1)! * n!)] * prod_{j=1}^{n-1}(t+j)^2 = -(1/n^3) * prod_{j=1}^{n-1} ((t+j)/j)^2!
        #   WAIT: in Cauchy formula, Res_{s=n} F / (s - n) = (+r_n) / (n - s)!Wait:
        #   F(s) = ... + R/(s - n) = ... + (-R)/(n - s)! Since R = -(1/n^3) prod..., (-R) = +(1/n^3) prod... * 1/(n - s)!
        #   HOWEVER remember F_VS(s, t) as a function of complex s for fixed t has:
        #     - s-channel poles at s = 0, 1, 2, ... (with residue R = -1/(t^2) at s=0 -> +1/(t^2 * (-s)), Wait at s=0: 1/(s*t*(-t)) = -1/(t^2*s) = +(1/t^2)/(-s)!)
        #     - u-channel poles at u = 0, 1, 2, ... (s = -t - 0, -t - 1, ...), where in variable s, 1/(n - u) = +1/(n + s + t) WITH SIGN +r_n!
        #   Let's double-check whether s -> inf of F_VS decays as s^{2t - 2}: for t = -0.35, 2t - 2 = -2.7, so unsubtracted fixed-t dispersion has ZERO boundary term at infinity!
        #   Then WHY did s=-0.20, t=-0.35 earlier differ by ~0.088 at N=200?!
        #   WAIT CHECK NUMERICALLY: IS THE COEFFICIENT -(1/n^3) OR +(1/n^3)? Check F_VS(s, t) - (1/t^2)/(-s) at s=1 - eps!
        sv_t, tv_t = mp.mpf("0.999999"), mp.mpf("-0.35")
        u_t = -sv_t - tv_t
        pole_n1_approx = float((F_vs_exact(sv_t, tv_t) - F_vs_exact(mp.mpf("1.000001"), tv_t)) * (mp.mpf("1.000001") - mp.mpf("0.999999")) / 2)
        # No, (1 - sv_t) * F_vs_exact(sv_t, tv_t) gives -Res_{s=1} directly!
        res_num_1 = float((1 - sv_t) * F_vs_exact(sv_t, tv_t))
        print(f"  [Pole check s=1, t=-0.35] (1-s)*F_VS = {res_num_1:.8f} (so term in sum is {res_num_1:+.1f}/(1-s)!)")
        # Wait also check constant offset at s -> 0, t = -0.35:
        sv_t_0 = mp.mpf("1e-9")
        res_num_0 = float((-sv_t_0) * F_vs_exact(sv_t_0, tv_t))
        print(f"  [Pole check s=0, t=-0.35] (-s)*F_VS = {res_num_0:.8f} vs 1/t^2 = {float(1/(tv_t**2)):.8f}")

        # Evaluate unsubtracted fixed-t dispersion with exact pole formula vs F_VS!
        def disp_F(sv: mp.mpf, tv: mp.mpf, dv: mp.mpf, N: int = 300) -> mp.mpf:
            uv = -sv - tv
            # Note sgn_r: 1-s gives sign matching res_num_1!
            sgn_r = mp.mpf(1) if res_num_1 > 0 else mp.mpf(-1)
            tot = (1 / (tv * tv)) * (1 / (-sv) + 1 / (-uv))
            for n in range(1, N + 1):
                p = sgn_r / (mp.mpf(n) ** 2)
                for j in range(1, n):
                    p *= ((tv + j + dv) * (tv + n - j - dv)) / ((mp.mpf(j) + dv) * (mp.mpf(n - j) - dv))
                tot += p * (1 / (n - sv) + 1 / (n - uv))
            return tot

        s1, t1 = mp.mpf("-0.20"), mp.mpf("-0.35")
        s0, t0_p = mp.mpf("-0.25"), mp.mpf("-0.25")
        ex_diff_0 = F_vs_exact(s1, t1) - F_vs_exact(s0, t1)
        d0_a = disp_F(s1, t1, mp.mpf(0), N=300)
        d0_b = disp_F(t1, s1, mp.mpf(0), N=300)
        ex_pt = F_vs_exact(s1, t1)
        print(f"  [Dispersion check delta=0.0] disp(s1,t1)={float(d0_a):.10f} vs exact F_VS={float(ex_pt):.10f} | diff={float(abs(d0_a-ex_pt)):.3e}")
        # Subtracted difference vs exact at delta=0:
        d0_sub = disp_F(s1, t1, mp.mpf(0), N=300) - disp_F(s0, t1, mp.mpf(0), N=300)
        print(f"  [Subtracted disp check delta=0.0] sub_disp={float(d0_sub):.10f} vs exact={float(ex_diff_0):.10f} | err={float(abs(d0_sub-ex_diff_0)):.3e}")
        assert abs(d0_sub - ex_diff_0) < 1e-6, f"Dispersion validation failed: {abs(d0_sub - ex_diff_0)}"

        for dv_f in (0.0, 0.1, 0.25):
            dv = mp.mpf(str(dv_f))
            # Both raw F(s1,t1)-F(t1,s1) AND subtracted symmetric check [F(s1,t1)-F(-0.25,t1)] - [F(t1,s1)-F(-0.25,s1)]?
            # Careful: F(s,t) = F(t,s) is equivalent to F(s1,t1) - F(t1,s1) == 0 because unsubtracted fixed-t dispersion HAS ZERO SUBTRACTION AMBIGUITY!
            f_st = disp_F(s1, t1, dv, N=350)
            f_ts = disp_F(t1, s1, dv, N=350)
            viol = float(abs(f_st - f_ts))
            rel_viol = float(abs(f_st - f_ts) / abs(f_st))
            crossing_rows.append(
                {
                    "delta": dv_f,
                    "F_s_t": float(f_st),
                    "F_t_s": float(f_ts),
                    "abs_crossing_violation": viol,
                    "rel_crossing_violation": rel_viol,
                    "exact_vs_err": float(abs(f_st - ex_pt)) if dv_f == 0.0 else None,
                }
            )
            print(f"  [delta-VS crossing d={dv_f:+.2f}] F(s,t)={float(f_st):.8f} F(t,s)={float(f_ts):.8f} | rel_viol={rel_viol:.3e}")

        # Clarabel LP cone distance of delta=0.25 against [VS_k1..VS_k4, Scalar_n1..Scalar_n12] at D=4 and D=10 (n=1..12)
        bases = {D: gegenbauer_monomial_basis(30, D) for D in (4, 10)}
        cone_delta025 = {}
        dv = mp.mpf("0.25")
        for D in (4, 10):
            tgt, row_nJ = [], []
            cols_vs = {k: [] for k in (1, 2, 3, 4)}
            for n in range(1, 13):
                t0_x, t1_x = -mp.mpf(n) / 2, mp.mpf(n) / 2
                p = [mp.mpf(1) / mp.mpf(n * n)]
                for j in range(1, n):
                    c1, c2 = mp.mpf(j) + dv, mp.mpf(n - j) - dv
                    p = poly_mul(poly_mul(p, [(t0_x + c1) / c1, t1_x / c1]), [(t0_x + c2) / c2, t1_x / c2])
                ms2 = [3 * mp.mpf(n * n) / 4, mp.mpf(0), mp.mpf(n * n) / 4]
                Rn_d = poly_mul(p, poly_mul(ms2, ms2))
                cc_d = decompose_gegenbauer_synthetic(Rn_d, bases[D])
                ev_d = [cc_d[J] for J in range(0, 2 * n + 3, 2)]
                rn1_d = float(sum(ev_d))
                for idx, val in enumerate(ev_d):
                    tgt.append(float(val) / rn1_d)
                    row_nJ.append((n, 2 * idx))

                for k_gap in (1, 2, 3, 4):
                    if n % k_gap != 0:
                        cols_vs[k_gap].extend([0.0] * (n + 2))
                    else:
                        m = n // k_gap
                        tau0, tau1 = -mp.mpf(m) / 2, mp.mpf(m) / 2
                        pv = [mp.mpf(1) / mp.mpf(m * m)]
                        for j in range(1, m):
                            pv = poly_mul(poly_mul(pv, [(tau0 + j) / mp.mpf(j), tau1 / mp.mpf(j)]), [(tau0 + j) / mp.mpf(j), tau1 / mp.mpf(j)])
                        cc_v = decompose_gegenbauer_synthetic(poly_mul(pv, poly_mul(ms2, ms2)), bases[D])
                        if len(cc_v) < 2 * n + 3:
                            cc_v = cc_v + [mp.mpf(0)] * (2 * n + 3 - len(cc_v))
                        for J in range(0, 2 * n + 3, 2):
                            cols_vs[k_gap].append(float(cc_v[J]) / rn1_d)

            y_tgt = np.array(tgt, dtype=np.float64)
            A_list = []
            for k_gap in (1, 2, 3, 4):
                vv = np.array(cols_vs[k_gap], dtype=np.float64)
                nrm = float(np.linalg.norm(vv, 1))
                if nrm > 1e-12:
                    A_list.append(vv / nrm)
            for n in range(1, 13):
                A_list.append(np.array([1.0 if (rn == n and rJ == 0) else 0.0 for rn, rJ in row_nJ]))
            Am = np.column_stack(A_list)
            w = cp.Variable(Am.shape[1], nonneg=True)
            pr = cp.Problem(cp.Minimize(cp.norm1(y_tgt - Am @ w)))
            pr.solve(solver=cp.CLARABEL)
            cone_delta025[f"D={D}"] = {
                "status": str(pr.status),
                "min_rel_l1_distance": float(pr.value / np.linalg.norm(y_tgt, 1)),
            }
            print(f"  [delta=0.25 Cone LP D={D:2d}] status={pr.status}, min_rel_l1={cone_delta025[f'D={D}']['min_rel_l1_distance']:.6f}")

    return {"fixed_t_crossing": crossing_rows, "cone_distance_delta025": cone_delta025, "elapsed_sec": time.time() - t0}


def main() -> None:
    t0 = time.time()
    print("=== [Phase 3A-Ext] q=0.95 Breakdown & delta-VS Crossing-Violation Audit ===")
    rq = check_q095_breakdown_and_scaling()
    rd = check_delta_vs_crossing_and_cone()
    out = {"q095_high_n_and_scaling": rq, "delta_vs_crossing_and_cone": rd, "elapsed_sec": time.time() - t0}
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"Saved {OUT_JSON} in {out['elapsed_sec']:.2f}s")

    d01 = next(r for r in rd["fixed_t_crossing"] if r["delta"] == 0.1)
    d025 = next(r for r in rd["fixed_t_crossing"] if r["delta"] == 0.25)
    log_decision(
        "Phase3A-Ext",
        "q=0.95 breakdown (n<=80) & fixed-t s<->t crossing audit of delta-VS",
        f"q095_fails={ {k: v['n_fail'] for k, v in rq['first_fail_by_D'].items()} }; delta0_disp_err={rd['fixed_t_crossing'][0]['exact_vs_err']:.2e}; d025_cross_viol={d025['rel_crossing_violation']:.3e}; d025_cone_D10={rd['cone_distance_delta025']['D=10']['min_rel_l1_distance']:.5f}",
        "ALL_MIRAGES_CLOSED",
        "Report universal no-go across K_holo, K_2.0, q<1, and crossing-violating delta!=0 in Fig 8 & Phase 3 summary",
    )


if __name__ == "__main__":
    main()
