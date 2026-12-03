"""Independent conic model for the pinned main Attack 1 discretization."""
import json
from pathlib import Path
import sys

import clarabel
import numpy as np
from scipy import sparse

HERE = Path(__file__).resolve().parent
BUILDER = HERE.parent / "nonstring_4d_graviton/attack1_extremal_spectrum"


def impact(metadata):
    kind, *args = metadata
    if kind in {"h0+", "h0-", "h4+", "h4-", "2x2"}:
        mass_sq, spin = args
        return 2 * spin / np.sqrt(mass_sq)
    if kind.startswith("r2_"):
        return args[1]
    if kind.startswith("b_"):
        return args[0]
    if kind.startswith(("binf", "ray_Jinf")):
        return np.inf
    if kind.startswith("fwd_") or kind == "ray_dB3_pure":
        return 0.0
    raise ValueError(metadata)


def system():
    sys.path.insert(0, str(BUILDER))
    import exact_sum_rules_4d as reference

    ctx = reference.build_context(
        mode=reference.MODE_COUPLED, R=8, p_max_f=0.995, p_ir_f=0.01, dps=60
    )
    eq = reference.equilibrate_system(ctx)
    return ctx, eq, *(np.array([impact(m) for m in ctx[key]])
                     for key in ("sc_metas", "psd_metas"))


def solve_conic(matrix, rhs, tail, tail_rhs, tail_cones, objective, tol):
    weights = matrix.shape[1] - len(objective)
    base = sparse.hstack((-sparse.eye(weights), sparse.csc_matrix((weights, len(objective)))))
    con = sparse.vstack((matrix, base, *tail), format="csc")
    b = np.concatenate((rhs, np.zeros(weights), *tail_rhs))
    q = np.r_[np.zeros(weights), objective]
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.max_threads = 2
    settings.max_iter = 350
    settings.tol_gap_abs = settings.tol_gap_rel = settings.tol_feas = tol
    cones = [clarabel.ZeroConeT(len(rhs)), *tail_cones]
    return clarabel.DefaultSolver(sparse.csc_matrix((len(q), len(q))), q, con, b, cones, settings).solve()


def primal(eq, sc, psd, sign=1, *, fixed=None, mode="phase", tol=1e-8, keep_witness=False):
    # Use (trace/2, diagonal difference/2, off-diagonal) as native SOC variables.
    u, v, off = (eq[k][psd] for k in ("M_0p_s", "M_4p_s", "M_04_s"))
    block = np.stack((u + v, u - v, off), axis=1).reshape(-1, u.shape[-1])
    gs = -eq["v_g0_s"]
    fs = -eq["v_f0_s"]
    a, t = eq["v_a3_s"], eq["v_a3sq_s"]
    rhs = sign * eq["v_pole_s"]
    heavy = np.vstack((eq["M_sc_s"][sc], gs, block)).T
    coupling = [fs]
    if fixed is None:
        # Represent the Schur cone by slack (s0,s1,s2): t=(s0+s1)/2,
        # a=s2/2, with s0-s1=2. This gives (1+t,t-1,2a) in SOC(3).
        coupling.extend((-t / 2, -t / 2, -a / 2))
    else:
        rhs = rhs + fixed * a + fixed**2 * t
    fields = np.column_stack((heavy, *coupling))
    nw = int(sc.sum()) + 1
    nblocks = int(psd.sum())
    nweight = nw + 3 * nblocks
    n0 = fields.shape[1]
    m = fields.shape[0]
    cones = [clarabel.NonnegativeConeT(nw)] + [clarabel.SecondOrderConeT(3)] * nblocks
    if mode == "phase":
        fields = np.column_stack((fields, np.zeros(m), np.eye(m)))
    n = fields.shape[1]
    tail, tail_rhs = [], []
    if fixed is None:
        constraint = sparse.csc_matrix(([1., -1.], ([0, 0], [n0-3, n0-2])), shape=(1, n))
        tail.append(constraint)
        tail_rhs.append([2.])
        cones.append(clarabel.ZeroConeT(1))
        schur = np.arange(n0 - 3, n0)
        tail.append(sparse.csc_matrix((-np.ones(3), (np.arange(3), schur)), shape=(3, n)))
        tail_rhs.append(np.zeros(3))
        cones.append(clarabel.SecondOrderConeT(3))
    q = np.zeros(n - nweight)
    if mode == "phase":
        distance_idx = n0 + np.arange(m + 1)
        tail.append(sparse.csc_matrix((-np.ones(m+1), (np.arange(m+1), distance_idx)), shape=(m+1, n)))
        tail_rhs.append(np.zeros(m+1))
        cones.append(clarabel.SecondOrderConeT(m+1))
        q[n0 - nweight] = 1.
    if mode == "max":
        q[n0 - 1 - nweight] = -0.5
    sol = solve_conic(sparse.csc_matrix(fields), rhs, tail, tail_rhs, cones, q, tol)
    x, y = np.asarray(sol.x), np.asarray(sol.z[:m])
    scale = np.linalg.norm(eq["v_pole_s"])
    obs = {
        "status": str(sol.status), "requested_tol": tol, "iterations": sol.iterations,
        "primal_residual_reported": sol.r_prim, "dual_residual_reported": sol.r_dual,
        "abs_gap_reported": float(abs(sol.obj_val - sol.obj_val_dual)) if np.isfinite(sol.obj_val) else None,
        "equation_residual_relative": np.linalg.norm(fields[:, :n0] @ x[:n0] - rhs) / scale,
        "min_nonnegative": float(x[:nw].min()),
        "min_block_soc_slack": float(np.min(x[nw:nweight:3] - np.hypot(x[nw+1:nweight:3], x[nw+2:nweight:3]))) if nblocks else None,
    }
    if fixed is None:
        obs.update(a3=float(x[n0-1]/2), a3sq_variable=float((x[n0-3]+x[n0-2])/2),
                   schur_cone_slack=float(x[n0-3] - np.hypot(x[n0-2], x[n0-1])))
    if mode == "phase":
        obs["relative_distance"] = float(x[n0] / scale)
    if keep_witness:
        return obs, x[:n0]
    return obs, y


def run():
    ctx, eq, bs, bp = system()
    rows = {}
    for cap in (40, 41, 42, 43, 44, 45, 60, 150, 500, float("inf")):
        key = str(cap)
        sc, psd = bs <= cap, bp <= cap
        record = {"scalars": int(sc.sum()), "blocks": int(psd.sum()), "phase": {}}
        rows[key] = record
        for sign in (1, -1):
            obs, _ = primal(eq, sc, psd, sign)
            record["phase"][str(sign)] = obs
        print(key, [record["phase"][str(s)]["relative_distance"] for s in (1, -1)], flush=True)
    sc, psd = bs <= np.inf, bp <= np.inf
    bounds = [primal(eq, sc, psd, mode="max", tol=tol)[0] for tol in (1e-7, 1e-8, 1e-9)]
    print("bounds", [(r["status"], r["a3"]) for r in bounds], flush=True)
    fixed = {}
    for pin in (2.98, 2.995, 3.0, 3.00625, 3.009375, 3.015):
        fixed[str(pin)] = {mode: primal(eq, sc, psd, fixed=pin, mode=mode)[0]
                           for mode in ("direct", "phase")}
        print("fixed", pin, [(r["status"], r["equation_residual_relative"]) for r in fixed[str(pin)].values()], flush=True)
    tolerance_checks = {}
    for cap in (40, 41, 45):
        tolerance_checks[str(cap)] = [
            primal(eq, bs <= cap, bp <= cap, tol=tol)[0] for tol in (1e-7, 1e-9)
        ]
    with (HERE / "attack1_results.json").open("w") as handle:
        json.dump({"scalars": len(bs), "blocks": len(bp), "equations": ctx["nvar"],
                   "clarabel_version": clarabel.__version__,
                   "scan": rows, "schur_max": bounds, "fixed": fixed,
                   "cap_tolerance_checks": tolerance_checks},
                  handle, indent=2, allow_nan=False)
        handle.write("\n")


if __name__ == "__main__":
    run()
