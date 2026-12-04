"""Task 1: complete-spin outside certificates on the hybrid model H(beta, j0).

H(beta, j0): 16C's boundary case (r = 8, q0 = 4e-4, E = p_min = 0.01, 4x mass grid of 73 nodes on
[1, 4000], caps 2(2J+1)dx/(pi lam x^4), 16C source and cut-matched contacts), with every spin
J >= 0 at every mass node: rows for J <= J_A(x) = max(j0, ceil(beta sqrt x)) are the exported
float rows of the theta-uniform fine rule (csmodel.fine_rule, per_period 1), rows for J > J_A(x)
are the continuum integrals, controlled only through the rigorous Parseval tail. No Bessel
surrogate blocks.

    python outside.py build  --cache DIR [--beta 300 --j0 1000]
    python outside.py ray K  --cache DIR [--beta 300 --j0 1000]     -> certs/outside_<tag>_ray<K>.json
"""
from __future__ import annotations

import argparse
import json
import pickle
import subprocess
import sys
import time
from fractions import Fraction as F
from pathlib import Path

import numpy as np

import certify as cf
import csmodel as cs
import separator as sep
import vbasis as vb

HERE = Path(__file__).resolve().parent
UV = ["uv", "run", "--isolated", "--no-project", "--with", "python-flint==0.9.0", "python", "-I"]
REL = 1e-7  # robust variant: per-state tolerance rel * sum_i |y_i||row_i| (quadconv: float floor rho_max = 1.12e-8 at x = 4000)


CAP_POWER = 4  # 16C's historical cap 2(2J+1)dx/(pi lam x^4); 3 = unitarity-normalized cap (X15B derivation)


def tag(beta, j0):
    f = sep.CASE["factor"]
    return f"b{int(beta)}_j{int(j0)}" + ("" if f == 4 else f"_f{f}") + ("" if CAP_POWER == 4 else f"_p{CAP_POWER}")


def cache_tag(beta, j0):
    f = sep.CASE["factor"]
    return f"b{int(beta)}_j{int(j0)}" + ("" if f == 4 else f"_f{f}")


def recap(S, tails, power):
    """Caps and tail coefficients for cap power `power` (rows unchanged): explicit caps recomputed
    from 16C's cap_value(J, dx, x, power) as model data, tail coefficients scaled by x^(4-power)."""
    if power == 4:
        return S, tails
    dx_of = {n["x"]: n["dx"] for n in S["nodes_list"]}
    S = dict(S)
    for key, meta in (("sc_cap", "sc_meta"), ("bl_cap", "bl_meta")):
        J, X = S[meta][:, 1], S[meta][:, 2]
        S[key] = cs.ic.cap_value(J, np.array([dx_of[v] for v in X]), X, power)
    tails = [dict(t, coef=t["coef"] * t["x"] ** (4 - power), Rs=t["Rs"] * t["x"] ** (4 - power)) for t in tails]
    return S, tails


def cache_paths(cache, beta, j0):
    c = Path(cache)
    c.mkdir(parents=True, exist_ok=True)
    return c / f"states38_{cache_tag(beta, j0)}.npz", c / f"tails_{cache_tag(beta, j0)}.pkl"


def exact_basis():
    cols, labels = vb.basis()
    Be = np.array([[float(v) for v in c] for c in cols]).T
    norms = np.linalg.norm(Be, axis=0)
    return cols, labels, Be, norms


def build(cache, beta, j0):
    p_states, p_tails = cache_paths(cache, beta, j0)
    t0 = time.time()
    S = sep.build_states(np.eye(38), beta=beta, j0=j0, verbose=True)
    np.savez(p_states, sc_rows=S["sc_rows"], sc_cap=S["sc_cap"], bl_rows=S["bl_rows"], bl_cap=S["bl_cap"],
             sc_meta=np.array([(0 if k == "eq" else 1, j, x) for k, j, x in S["sc_meta"]]),
             bl_meta=np.array([(2, j, x) for _, j, x in S["bl_meta"]]),
             nodes=np.array([(n["x"], n["dx"], n["J_A"], n["n_p"]) for n in S["nodes"]]))
    print("states", S["sc_rows"].shape, S["bl_rows"].shape, round(time.time() - t0, 1), flush=True)
    _, _, Be, norms = exact_basis()
    tails = sep.tail_factors(Be / norms, S["nodes"])
    pickle.dump(tails, open(p_tails, "wb"))
    print("tails", len(tails), round(time.time() - t0, 1), flush=True)


def load(cache, beta, j0):
    p_states, p_tails = cache_paths(cache, beta, j0)
    z = np.load(p_states)
    S = {k: z[k] for k in z.files}
    S["nodes_list"] = [dict(x=float(a), dx=float(b), J_A=int(c), n_p=int(d)) for a, b, c, d in S["nodes"]]
    return S, pickle.load(open(p_tails, "rb"))


def round_dyadic(c, bits=44):
    s = int(np.floor(np.log2(np.max(np.abs(c))))) if np.any(c) else 0
    k = bits - s
    return [F(int(round(v * 2.0 ** k)), 1) / F(2) ** k for v in c]


def run_tailcert(y, nodes, work):
    inp, out = work / "tc_in.json", work / "tc_out.json"
    json.dump(dict(y=[str(v) for v in y], nodes=[dict(x=str(F(n["x"]))) for n in nodes], prec=128), open(inp, "w"))
    subprocess.run(UV + [str(HERE / "tailcert.py"), str(inp), str(out)], check=True)
    return json.load(open(out))


def certify_ray(k, S, tails, beta, j0, work, src, C, d=None):
    """Outside certificate along g = center + t d; d defaults to 16C ray k = (0, d2, d3, 0)."""
    cols, labels, Be, norms = exact_basis()
    Bn = Be / norms
    if d is None:
        d2, d3 = sep.DIRECTIONS[k]
        d = (0, d2, d3, 0)
    center = [float(v) for v in sep.CENTER]
    bc = src + C @ np.array(center)
    Cd = C @ np.array(d, dtype=float)
    SV = dict(sc_rows=S["sc_rows"] @ Bn, sc_cap=S["sc_cap"], bl_rows=S["bl_rows"] @ Bn, bl_cap=S["bl_cap"])
    t0 = time.time()
    res = sep.optimize(SV, Bn.T @ bc, Bn.T @ Cd, tails)
    t_opt = time.time() - t0
    c = round_dyadic(res["v"] / norms)
    y = [sum((ci * col[i] for ci, col in zip(c, cols)), F(0)) for i in range(38)]
    assert vb.in_V(y)
    Yint, D = cf.common_den(y)
    # exact pairings with the source and the contact columns (16C float data read as dyadics)
    yC = [cf.dot_exact(y, C[:, i]) for i in range(4)]
    yb_center = cf.dot_exact(y, src) + sum((F(g) * v for g, v in zip(sep.CENTER, yC)), F(0))
    yCd = sum((F(di) * v for di, v in zip(d, yC)), F(0))
    t1 = time.time()
    sig = cf.support_upper(Yint, D, S["sc_rows"], S["sc_cap"], S["bl_rows"], S["bl_cap"])
    sig_rob = cf.support_upper(Yint, D, S["sc_rows"], S["sc_cap"], S["bl_rows"], S["bl_cap"], rel=REL)
    t_sup = time.time() - t1
    tc = run_tailcert(y, S["nodes_list"], work)
    tail, per_node = cf.tail_upper(S["nodes_list"], tc, cs.LAM, CAP_POWER)
    out = dict(ray=k, direction=[int(v) for v in d], model=dict(beta=beta, j0=j0, cap_power=CAP_POWER, **sep.CASE), basis_labels=labels,
               coeffs=[str(v) for v in c], y=[str(v) for v in y], D=str(D),
               solver=dict(status=res["status"], objective=res["obj"], iterations=res["iters"], seconds=round(t_opt, 1)))
    if yCd <= 0:
        out.update(verdict="NO_CERTIFICATE", reason="y . C d <= 0")
        return out
    t_cert = cf.ceil_dyadic((sig + tail - yb_center) / yCd)
    t_rob = cf.ceil_dyadic((sig_rob + tail - yb_center) / yCd)
    # exact re-check of the defining inequality at the reported t_cert (strict exclusion for t > t_cert)
    assert yb_center + t_cert * yCd >= sig + tail
    out.update(
        y_dot_b_center=str(yb_center), y_dot_Cd=str(yCd),
        sigma_explicit_upper=str(sig), sigma_explicit_robust_upper=str(sig_rob), robust_rel=REL,
        tail_upper=str(tail), tail_per_node=[float(v) for v in per_node],
        tail_seconds=tc["seconds"], support_seconds=round(t_sup, 1),
        t_out_certified=str(t_cert), t_out_certified_float=float(t_cert),
        t_out_robust=str(t_rob), t_out_robust_float=float(t_rob),
        t_out_numerical=float((sig + tail - yb_center) / yCd),
        verdict="CERTIFIED_OUTSIDE")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=("build", "ray", "dir", "nodes"))
    ap.add_argument("ray", nargs="?", type=str)
    ap.add_argument("--name", default=None)
    ap.add_argument("--cache", required=True)
    ap.add_argument("--beta", type=float, default=300.0)
    ap.add_argument("--j0", type=int, default=1000)
    ap.add_argument("--factor", type=int, default=4, help="16C mass-grid factor (Task 5 convergence)")
    ap.add_argument("--cap-power", type=int, default=4, choices=(3, 4))
    a = ap.parse_args()
    global CAP_POWER
    CAP_POWER = a.cap_power
    sep.CASE["factor"] = a.factor  # in place: every default case argument sees it
    if a.stage == "build":
        build(a.cache, a.beta, a.j0)
        return
    S, tails = load(a.cache, a.beta, a.j0)
    S, tails = recap(S, tails, CAP_POWER)
    if a.stage == "nodes":
        (HERE / "results").mkdir(exist_ok=True)
        (HERE / "results" / f"nodes_{tag(a.beta, a.j0)}.json").write_text(json.dumps(S["nodes_list"], indent=1, allow_nan=False) + "\n")
        return
    src, C = sep.source_and_contacts()
    if a.stage == "dir":
        d = tuple(int(v) for v in a.ray.split(","))
        k, name = -1, a.name
    else:
        d, k = None, int(a.ray)
        name = f"ray{k:02d}"
    work = Path(a.cache) / f"work_{tag(a.beta, a.j0)}_{name}"
    work.mkdir(exist_ok=True)
    out = certify_ray(k, S, tails, a.beta, a.j0, work, src, C, d=d)
    (HERE / "certs").mkdir(exist_ok=True)
    path = HERE / "certs" / f"outside_{tag(a.beta, a.j0)}_{name}.json"
    path.write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")
    if (work / "tc_out.json").exists() and out["verdict"] == "CERTIFIED_OUTSIDE":
        (HERE / "certs" / f"tailcert_{tag(a.beta, a.j0)}_{name}.json").write_bytes((work / "tc_out.json").read_bytes())
    print(json.dumps({k: out[k] for k in ("ray", "verdict", "t_out_certified_float", "t_out_robust_float", "solver") if k in out}), flush=True)


if __name__ == "__main__":
    main()
