from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import importlib.util
import json
import os
import sys

import clarabel as cb
import mpmath as mp
import numpy as np
from scipy import sparse
from scipy.optimize import OptimizeWarning, linprog
import warnings

HERE = Path(__file__).resolve().parent
KERNEL = Path(os.environ.get("ATTACK1_KERNEL", HERE.parent /
                            "nonstring_4d_graviton/attack1_extremal_spectrum/exact_sum_rules_4d.py"))
EXPECTED_HASH = "71261fffbd47876a2efdb9fdcae86e8085dae8f308e56b276eda8ba96131bc44"


def string_expansion():
    # log Gamma(1-z)/Gamma(1+z) has odd coefficients 2*zeta(n)/n.
    # Newton identities for s+t+u=0 give p3=3stu and p5=5stu*(s²+t²+u²)/2.
    import sympy as s
    x, y = s.symbols("s t")
    z = -x - y
    assert s.expand(x**3 + y**3 + z**3 - 3*x*y*z) == 0
    assert s.expand(2*(x**5 + y**5 + z**5) - 5*x*y*z*(x*x + y*y + z*z)) == 0
    return {"g0": float(2*mp.zeta(3)), "g2": float(2*mp.zeta(5)),
            "g3": float(2*mp.zeta(3)**2), "g2_basis": "s²+st+t²",
            "g3_basis": "stu", "a3": 0, "f0": 0}


def solve(matrix, rhs, c, cones):
    cfg = cb.DefaultSettings()
    cfg.verbose = False
    cfg.max_threads = 2
    cfg.max_iter = 700
    cfg.tol_gap_abs = cfg.tol_gap_rel = cfg.tol_feas = 1e-10
    return cb.DefaultSolver(sparse.csc_matrix((len(c), len(c))), np.array(c),
                            sparse.csc_matrix(matrix), np.array(rhs), cones, cfg).solve()


def phase(data, rhs):
    sc, u, v, h = data
    # At the helicity-preserving tree point try diagonal blocks first.
    # A witness in this subcone is also a witness in the full cone.
    diagonal = np.concatenate((sc, u, v)).T
    # SciPy forwards this HiGHS setting while warning that it is not a
    # linprog-level option. The native HiGHS solver uses the two-thread cap.
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore",message=r"Unrecognized options detected:.*threads",
                                category=OptimizeWarning)
        lp = linprog(np.ones(diagonal.shape[1]), A_eq=diagonal, b_eq=rhs,
                     bounds=(0, None), method="highs",
                     options={"primal_feasibility_tolerance":1e-9,
                              "dual_feasibility_tolerance":1e-9,"threads":2})
    if lp.success:
        resid = float(np.max(np.abs(diagonal@lp.x-rhs)))
        if resid<=1e-6 and np.min(lp.x)>=0:
            return {"status":"diagonal primal witness","epsilon":resid,
                    "residual_inf":resid,"min_cone_slack":float(np.min(lp.x)),
                    "nonzero_diagonal_weights":[[int(i),float(lp.x[i])] for i in np.flatnonzero(lp.x)]}
    n, m = len(sc), len(u)
    raw = np.concatenate((sc, u+v, u-v, h), axis=0).T
    # Primal coordinates per block: (trace, diagonal difference, 2*offdiag)/2.
    order = np.r_[np.arange(n), n+np.arange(3*m).reshape(3, m).T.ravel()]
    raw = sparse.csc_matrix(raw[:, order])
    d, k = raw.shape
    col = sparse.csc_matrix(-np.ones((d, 1)))
    matrix = sparse.vstack((sparse.hstack((raw, col)), sparse.hstack((-raw, col)),
                            -sparse.eye(k+1)), format="csc")
    cones = [cb.NonnegativeConeT(2*d), cb.NonnegativeConeT(n)] + [cb.SecondOrderConeT(3)]*m
    cones.append(cb.NonnegativeConeT(1))
    sol = solve(matrix, np.r_[rhs, -rhs, np.zeros(k+1)], np.r_[np.zeros(k), 1.], cones)
    x = np.array(sol.x)
    blocks = x[n:k].reshape(-1, 3)
    slack = min(np.min(x[:n]), np.min(blocks[:, 0]-np.linalg.norm(blocks[:, 1:], axis=1)))
    return {"status": str(sol.status), "epsilon": float(x[-1]),
            "residual_inf": float(np.max(np.abs(raw @ x[:-1]-rhs))),
            "min_cone_slack": float(slack)}


class Dual:
    def __init__(self, data):
        sc, u, v, h = data
        self.n, self.m = len(sc), len(u)
        self.d = sc.shape[1]
        # Enforce scalar >= margin and PSD matrix >= margin*I.
        block = np.stack((u+v, u-v, h), axis=1).reshape(-1, self.d)
        self.matrix = sparse.csc_matrix(np.vstack((
            np.column_stack((np.eye(self.d), np.zeros(self.d))),
            np.column_stack((-np.eye(self.d), np.zeros(self.d))),
            np.column_stack((-sc, np.ones(self.n))),
            np.column_stack((-block, np.tile([2, 0, 0], self.m))),
        )))
        self.cones = [cb.ZeroConeT(1), cb.NonnegativeConeT(2*self.d+self.n)] + [cb.SecondOrderConeT(3)]*self.m
        self.c = np.r_[np.zeros(self.d), -1.]
        self.b = np.r_[-1., np.full(2*self.d, 1e6), np.zeros(self.n+3*self.m)]

    def at(self, rhs):
        row = sparse.csc_matrix(np.r_[rhs/np.linalg.norm(rhs), 0.][None, :])
        matrix = sparse.vstack((row, self.matrix))
        sol = solve(matrix, self.b, self.c, self.cones)
        return float(sol.x[-1]), np.array(sol.x[:-1])


def exact_certificate(ctx, dual, g0_range, a3):
    """Verify on the original unscaled binary64 inputs, as exact rationals."""
    y = [int(round(x/max(abs(dual))*10**13)) for x in dual]
    return verify_integer_dual(ctx, y, g0_range, a3)


def verify_integer_dual(ctx, y, g0_range, a3):

    def dot(row):
        return sum(Q(float(x))*c for x, c in zip(row, y, strict=True) if x and c)

    lo, hi = g0_range
    slope = dot(ctx["v_g0_f"])
    pole = dot(ctx["v_pole_f"]) + a3*dot(ctx["v_a3_f"]) + a3*a3*dot(ctx["v_a3sq_f"])
    b_max = pole + max(lo*slope, hi*slope)
    min_scalar = min(map(dot, ctx["M_sc_raw"]))
    min_diag, min_det = None, None
    for row_u, row_v, row_h in zip(*(ctx["M_"+k+"_raw"] for k in ("0p", "4p", "04")), strict=True):
        u, v, h = map(dot, (row_u, row_v, row_h))
        diag, det = min(u, v), u*v-h*h/4
        min_diag = diag if min_diag is None else min(min_diag, diag)
        min_det = det if min_det is None else min(min_det, det)
    assert b_max < 0 and min_scalar > 0 and min_diag > 0 and min_det > 0
    return {"integer_dual": y, "g0_interval": list(map(str, g0_range)), "a3": a3,
            "rhs_upper": str(b_max), "g0_slope": str(slope),
            "min_scalar": str(min_scalar), "min_diag": str(min_diag), "min_det": str(min_det)}


def run():
    kernel_hash = sha256(KERNEL.read_bytes()).hexdigest()
    assert kernel_hash == EXPECTED_HASH
    spec = importlib.util.spec_from_file_location("pinned_sum_rules", KERNEL)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    results = []
    g0 = 2*float(mp.zeta(3))
    # Integral-test upper bound for 2*sum 1/n³ after N terms.
    n = 100_000
    # Integer grid rounds each term down by <1e-22.
    g0_floor = Q(sum(2*10**22//i**3 for i in range(1, n+1)), 10**22)
    g0_range = g0_floor, g0_floor + Q(n, 10**22) + Q(1, n*n)
    assert float(g0_range[0]) < g0 < float(g0_range[1])

    for R, nm, nb, j in [(6, 6, 8, 8), (8, 24, 36, 20)]:
        ctx = mod.build_context(mode=mod.MODE_COUPLED, R=R, p_max_f=.995, p_ir_f=.01,
                                n_m2=nm, n_b=nb, j_max_discrete=j)
        eq = mod.equilibrate_system(ctx)
        data = tuple(eq["M_"+k+"_s"] for k in ("sc", "0p", "4p", "04"))
        pole, c0, c3, c33 = (eq["v_"+k+"_s"] for k in ("pole", "g0", "a3", "a3sq"))

        def rhs(g, a):
            return pole + g*c0 + a*c3 + a*a*c33

        def bracket(f, lo, hi):
            assert f(lo)[0] < 0 and f(hi)[0] > 0
            for _ in range(12):
                mid = (lo+hi)/2
                if f(mid)[0] > 0:
                    hi = mid
                else:
                    lo = mid
            return [lo, hi]

        dual = Dual(data)
        tree_rhs = rhs(g0, 0.)
        tree = phase(data, tree_rhs)
        g_bracket = bracket(lambda g: dual.at(rhs(g, 0.)), 30., 45.)
        windows = {str(side): bracket(lambda a: dual.at(rhs(g0, side*a)), 1., 2.)
                   for side in (-1, 1)}
        certs = {}
        for a in (-3, 3):
            margin, y = dual.at(rhs(g0, a))
            certs[str(a)] = exact_certificate(ctx, y*eq["inv_c"], g0_range, a)
        for high in map(Q, (str(round(g_bracket[-1]+.05,4)), "37.5" if R==6 else "36.5", "40")):
            _, y = dual.at(rhs(float(high), 0))
            try:
                certs["g0"] = exact_certificate(ctx, y*eq["inv_c"], (high, high), 0)
            except AssertionError:
                continue
            break
        assert Q(certs["g0"]["g0_slope"]) < 0
        entry = {"R": R, "n_m2": nm, "n_b": nb, "j_max": j, "p_max": .995, "p_ir": .01,
                 "states": len(data[0])+len(data[1]), "psd_blocks": len(data[1]),
                 "equations": ctx["nvar"], "phase_tree": tree,
                 "normalized_dual_tree_margin": dual.at(tree_rhs)[0],
                 "g0_bracket": g_bracket, "abs_a3_brackets": windows, "certificates": certs}
        results.append(entry)
        print(R, tree["status"], tree["residual_inf"], g_bracket, windows, file=sys.stderr, flush=True)

    return {"kernel_sha256": kernel_hash, "wilson": string_expansion(), "finite_cones": results}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
