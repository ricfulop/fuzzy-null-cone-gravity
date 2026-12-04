"""Task 5: mass extension above x = 4000 for the outside certificates (same exact separator y).

16C's mass grid stops at x = 4000 (the last node carries a half bin). The extended model H_X continues
the last geometric segment (ratio r = x_72 / x_71) to X = 4000 r^K: node 72 gets its full bin and K new
nodes carry every spin J <= J_A(x) = max(1000, ceil(300 sqrt x)) explicitly plus the Arb Parseval tail.
For a certificate y of H(300, 1000), the explicit support and the tail of H_X are recomputed exactly:
    sigma_X = sigma - sigma_72(old bin) + sigma_72(full bin) + sum_new sigma_k,
    Tail_X  = Tail  - Tail_72(old bin)  + Tail_72(full bin)  + sum_new Tail_k,
(support_upper is a sum of per-state integer-dyadic upper bounds, so the subtraction is exact), giving a
certified t_out(H_X) with the same y. Contributions above X are only extrapolated numerically.

    python massext.py --cache DIR [--rays 0,6,12,18] [--K 9]   -> results/massext.json
"""
from __future__ import annotations

import argparse
import json
import time
from fractions import Fraction as F
from pathlib import Path

import numpy as np

import certify as cf
import csmodel as cs
import outside as od
import separator as sep

ic = cs.ic
HERE = Path(__file__).resolve().parent


def ext_grid(K):
    x, dx = ic.mass_nodes(sep.CASE["factor"])
    r = x[-1] / x[-2]
    xe = x[-1] * r ** np.arange(1, K + 1)
    allx = np.r_[x, xe]
    edges = np.r_[allx[0], np.sqrt(allx[1:] * allx[:-1]), allx[-1]]
    dxa = np.diff(edges)
    return x, dx, allx, dxa, r


def node_support(Yint, D, sc_rows, sc_cap, bl_rows, bl_cap):
    return cf.support_upper(Yint, D, sc_rows, sc_cap, bl_rows, bl_cap)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", required=True)
    ap.add_argument("--rays", default="0,6,12,18")
    ap.add_argument("--K", type=int, default=9)
    a = ap.parse_args()
    S, _ = od.load(a.cache, 300.0, 1000)
    x, dx, allx, dxa, r = ext_grid(a.K)
    n0 = len(x)
    x72, dx72_old, dx72_new = x[-1], dx[-1], dxa[n0 - 1]
    xe, dxe = allx[n0:], dxa[n0:]
    orig = ic.mass_nodes
    t0 = time.time()
    try:
        ic.mass_nodes = lambda f: (xe, dxe)
        E = sep.build_states(np.eye(38), beta=300.0, j0=1000, verbose=True)
    finally:
        ic.mass_nodes = orig
    print("extension states", E["sc_rows"].shape, E["bl_rows"].shape, round(time.time() - t0, 1), flush=True)
    m_sc = S["sc_meta"][:, 2] == x72
    m_bl = S["bl_meta"][:, 2] == x72
    nodes = S["nodes_list"]
    J72 = nodes[-1]["J_A"]
    sc_meta72 = S["sc_meta"][m_sc]
    bl_meta72 = S["bl_meta"][m_bl]
    cap_sc_new = np.array([cs.cap(int(j), dx72_new, x72) for j in sc_meta72[:, 1]])
    cap_bl_new = np.array([cs.cap(int(j), dx72_new, x72) for j in bl_meta72[:, 1]])
    out = dict(model="H_X: H(300, 1000) with the 16C mass grid continued geometrically above x = 4000",
               ratio=float(r), K=a.K, X=float(allx[-1]), extension_nodes=[dict(x=float(v), dx=float(w)) for v, w in zip(xe, dxe)],
               node72=dict(x=float(x72), dx_old=float(dx72_old), dx_new=float(dx72_new)), rays=[])
    for k in [int(v) for v in a.rays.split(",")]:
        c = json.loads((HERE / "certs" / f"outside_b300_j1000_ray{k:02d}.json").read_text())
        y = [F(v) for v in c["y"]]
        Yint, D = cf.common_den(y)
        s72_old = node_support(Yint, D, S["sc_rows"][m_sc], S["sc_cap"][m_sc], S["bl_rows"][m_bl], S["bl_cap"][m_bl])
        s72_new = node_support(Yint, D, S["sc_rows"][m_sc], cap_sc_new, S["bl_rows"][m_bl], cap_bl_new)
        per = []
        for xv in xe:
            ms, mb = np.array([m[2] == xv for m in E["sc_meta"]]), np.array([m[2] == xv for m in E["bl_meta"]])
            per.append(node_support(Yint, D, E["sc_rows"][ms], E["sc_cap"][ms], E["bl_rows"][mb], E["bl_cap"][mb]))
        work = Path(a.cache) / f"work_massext_ray{k:02d}"
        work.mkdir(exist_ok=True)
        tc = od.run_tailcert(y, E["nodes"], work)
        tail_e, tail_per = cf.tail_upper(E["nodes"], tc, cs.LAM)
        tc0 = json.loads((HERE / "certs" / f"tailcert_b300_j1000_ray{k:02d}.json").read_text())
        s72 = sum((F(tc0["nodes"][-1][f]["sqrt2N_upper"]) for f in ("eq", "opp", "mix")), F(0))
        t72_old = cf.kappa_upper(x72, dx72_old, cs.LAM) * s72 / (J72 + 1)
        t72_new = cf.kappa_upper(x72, dx72_new, cs.LAM) * s72 / (J72 + 1)
        sigX = F(c["sigma_explicit_upper"]) - s72_old + s72_new + sum(per, F(0))
        tailX = F(c["tail_upper"]) - t72_old + t72_new + tail_e
        yb, yCd = F(c["y_dot_b_center"]), F(c["y_dot_Cd"])
        tX = cf.ceil_dyadic((sigX + tailX - yb) / yCd)
        assert yb + tX * yCd >= sigX + tailX
        contrib = [float(s + t) for s, t in zip(per, tail_per)]
        # numerical extrapolation above X: geometric decay fitted on the last three nodes
        q = (contrib[-1] / contrib[-3]) ** 0.5 if contrib[-3] > 0 and contrib[-1] > 0 else None
        beyond = contrib[-1] * q / (1 - q) if q is not None and q < 1 else None
        rec = dict(ray=k, t_out_H=c["t_out_certified_float"], t_out_HX=str(tX), t_out_HX_float=float(tX),
                   shift=float(tX) - c["t_out_certified_float"],
                   node72_support_change=float(s72_new - s72_old), node72_tail_change=float(t72_new - t72_old),
                   extension_support_per_node=[float(v) for v in per], extension_tail_per_node=[float(v) for v in tail_per],
                   decay_ratio_per_node=q,
                   beyond_X_numerical_support_estimate=beyond,
                   beyond_X_numerical_t_shift=(beyond / float(yCd)) if beyond is not None else None,
                   verdict="CERTIFIED_OUTSIDE_HX")
        out["rays"].append(rec)
        print(json.dumps({kk: rec[kk] for kk in ("ray", "t_out_H", "t_out_HX_float", "shift", "decay_ratio_per_node", "beyond_X_numerical_t_shift")}), flush=True)
    (HERE / "results" / "massext.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
