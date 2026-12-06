"""Sum-line slope grid for Open Limit 18 (lane E-BAO, wave 25). Numerics on a grid, not a proof.

Director steer #12596 (operator ruling msg_b5bdf182) approved one untracked grid check: a single-thread job at nice 19,
about 1e5 Jacobian evaluations, $0, under the #668 headroom guard. It runs on the sum line (w0, wa) = (x, -x) over
x in [-1.0932, -0.9182], with Omega_m and h inside the frozen box. It reads only frozen inputs and writes only
sumline_slope_grid_status.json. It changes no rule, grade, record or frozen file.

At each grid point x, for each bracket factor:
  F(x) = min over nu = (Omega_m, h, omega_b) of |R|^2, the D01 BBN-variant profile of region_grid.make_objective, with
         R = [L^T (model - data); pull], cov_inv = L L^T, pull = (omega_b - mean) / sd;
  D(x) = dR/dx at fixed nu along the sum line, dR/dw0 - dR/dwa;
  s(x) = || (I - P) D ||, with P the orthogonal projection onto the free nuisance columns of J = dR/dnu.

At the constrained minimum R is orthogonal to the free nuisance columns, so dF/dx = 2 R.D and |dF/dx| <= 2 sqrt(F) s.
The primary P uses the Omega_m and h columns. A smaller P gives a larger s, so the primary value is the conservative
one. The sensitivity P uses all three columns. A nuisance parameter on its box edge is dropped from P (Danskin).

Open Limit 18 needs L = 2 sqrt(T) sup s <= 15, with T the level (chi2 MLE + 5.991, the largest over the factors).
The margin reported is 15 / (2 sqrt(T)) - sup s. The grid is refined by golden section at its maximum.

Plan-only is the default. --run performs the grid and writes the status file.
"""

import json
import math
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import bao_model as bm  # noqa: E402
import region_grid as rg  # noqa: E402
import verdict as gate  # noqa: E402

STATUS_PATH = HERE / "sumline_slope_grid_status.json"
EDGE_SOURCE = HERE / "upper_left_rays_status.json"
SCHEMA = "wave25-E-bao-cpl/sumline-slope-grid/v1"
X_LO, X_HI = -1.0932, -0.9182
N_GRID = 6001  # grid points per bracket factor
DELTA_X = 1.0e-5  # half-step of the sum-line central difference
FD_STEP = np.array([1.0e-6, 1.0e-6, 1.0e-8])  # central differences in (Omega_m, h, omega_b)
NU_TOL = 1.0e-9  # largest componentwise nuisance step at convergence
MAX_IT = 12
BOX_TOL = 1.0e-10
SV_TOL = 1.0e-8  # relative singular-value cut for the projection; cut directions stay unprojected (conservative)
OMEGA_B_FLOOR = 1.0e-6  # omega_b is unbounded above and must stay positive
L_TARGET = 15.0
JAC_CAP = 100000
REFINE_ITERS = 40
SAMPLE_EVERY = 100
ENVELOPE_H = 2.0e-5
TOL_OBJECTIVE = 1.0e-9
TOL_PROFILE = 1.0e-7
TOL_ENVELOPE = 1.0e-5
TOL_STATIONARY = 1.0e-5
TOL_PROJECTION = 1.0e-8
PROFILE_EXPECTED = 3  # Nelder-Mead profiles per factor: the start, the middle and the end

BUDGET = {"jacobians": 0, "residuals": 0}


def proj_norm(J, D, free):
    """||(I - P) D||, with P the projection onto the span of the free columns of J."""
    if not free:
        return float(np.linalg.norm(D)), np.zeros(0)
    U, sv, _ = np.linalg.svd(J[:, list(free)], full_matrices=False)
    Q = U[:, sv > SV_TOL * sv[0]]
    return float(np.linalg.norm(D - Q @ (Q.T @ D))), sv


def stationarity(J, r, free):
    """Free-column part of J^T r, relative to |J| |r|: zero at a constrained minimum."""
    if not free:
        return 0.0
    A = J[:, list(free)]
    return float(np.linalg.norm(A.T @ r) / (np.linalg.norm(A, 2) * np.linalg.norm(r)))


class Sumline:
    """The residual R, its nuisance Jacobian and the sum-line derivative for one bracket factor."""

    def __init__(self, ctx, factor):
        self.ctx = ctx
        self.factor = factor
        design = ctx["design"]
        self.nr = design["neutrino_radiation"]
        self.fit = design["rd_fit"]
        self.prior = design["prior_bbn"]
        self.chol = np.linalg.cholesky(ctx["cov_inv"])  # cov_inv = L L^T, so |L^T r|^2 = r^T cov_inv r
        self.lo = np.array([ctx["om_lo"], ctx["h_lo"], OMEGA_B_FLOOR])
        self.hi = np.array([ctx["om_hi"], ctx["h_hi"], np.inf])

    def resid(self, nu, x):
        """R at (w0, wa) = (x, -x) and nu = (Omega_m, h, omega_b). Its squared norm equals make_objective."""
        BUDGET["residuals"] += 1
        om, h, ob = float(nu[0]), float(nu[1]), float(nu[2])
        nr = self.nr
        omega_bc = om * h * h - self.ctx["omega_nu"]
        r_d = self.factor * gate.rd_fit_mpc(ob, omega_bc, nr["n_eff"], self.fit)
        orr = bm.omega_r(h, nr["omega_gamma_h2"], nr["n_eff"], nr["neutrino_energy_factor"])
        model = rg.bao_fast(self.ctx, om, h * r_d, orr, x, -x)
        bao = self.chol.T @ (model - self.ctx["data"])
        pull = (ob - self.prior["omega_b_mean"]) / self.prior["omega_b_sd"]
        return np.append(bao, pull)

    def jacobian(self, nu, x):
        """Central-difference Jacobian dR/dnu, 14 x 3, at (w0, wa) = (x, -x)."""
        BUDGET["jacobians"] += 1
        if BUDGET["jacobians"] > JAC_CAP:
            raise RuntimeError("Jacobian budget exceeded")
        cols = []
        for i in range(3):
            e = np.zeros(3)
            e[i] = FD_STEP[i]
            cols.append((self.resid(nu + e, x) - self.resid(nu - e, x)) / (2.0 * FD_STEP[i]))
        return np.column_stack(cols)

    def slope(self, nu, x):
        """dR/dx at fixed nu along the sum line: dR/dw0 - dR/dwa."""
        d = DELTA_X
        return (self.resid(nu, x + d) - self.resid(nu, x - d)) / (2.0 * d)

    def free(self, nu, cols):
        """Nuisance columns not on their box edge. omega_b (index 2) has no upper bound and is always free."""
        out = []
        for i in cols:
            if i < 2 and (nu[i] <= self.lo[i] + BOX_TOL or nu[i] >= self.hi[i] - BOX_TOL):
                continue
            out.append(i)
        return tuple(out)

    def solve(self, x, guess):
        """Gauss-Newton with backtracking on the squared norm, from a guess, to the nuisance minimum at x."""
        nu = np.clip(np.asarray(guess, dtype=float), self.lo, self.hi)
        r = self.resid(nu, x)
        F = float(r @ r)
        for it in range(1, MAX_IT + 1):
            J = self.jacobian(nu, x)
            step = -np.linalg.lstsq(J, r, rcond=1e-12)[0]
            t = 1.0
            while True:
                trial = np.clip(nu + t * step, self.lo, self.hi)
                rt = self.resid(trial, x)
                Ft = float(rt @ rt)
                if Ft <= F + 1e-12:
                    break
                t *= 0.5
                if t < 1e-6:
                    raise RuntimeError("line search stalled at x=%.10f" % x)
            moved = float(np.max(np.abs(trial - nu)))
            nu, r, F = trial, rt, Ft
            if moved <= NU_TOL:
                return nu, r, F, it
        raise RuntimeError("nuisance solve did not converge at x=%.10f" % x)

    def point(self, x, guess):
        """Solve, then the Jacobian and the sum-line slope at the solved nuisance point."""
        nu, r, F, its = self.solve(x, guess)
        J = self.jacobian(nu, x)
        D = self.slope(nu, x)
        free2 = self.free(nu, (0, 1))
        free3 = self.free(nu, (0, 1, 2))
        s2, sv2 = proj_norm(J, D, free2)
        s3, sv3 = proj_norm(J, D, free3)
        return {
            "x": float(x),
            "F": F,
            "nu": nu,
            "its": its,
            "s2": s2,
            "s3": s3,
            "dFdx": float(2.0 * (r @ D)),
            "stat": stationarity(J, r, free3),
            "free2": free2,
            "free3": free3,
            "sv2_min": float(sv2.min()) if sv2.size else 0.0,
            "sv3_min": float(sv3.min()) if sv3.size else 0.0,
        }


def refine_argmax(S, lo, hi, guess):
    """Golden-section maximum of s2 on [lo, hi]. The nuisance is re-solved from the grid guess at each point."""
    g = (math.sqrt(5.0) - 1.0) / 2.0
    a, b = lo, hi
    c, d = b - g * (b - a), a + g * (b - a)
    fc = S.point(c, guess)["s2"]
    fd = S.point(d, guess)["s2"]
    for _ in range(REFINE_ITERS):
        if fc > fd:
            b, d, fd = d, c, fc
            c = b - g * (b - a)
            fc = S.point(c, guess)["s2"]
        else:
            a, c, fc = c, d, fd
            d = a + g * (b - a)
            fd = S.point(d, guess)["s2"]
    x_best = 0.5 * (a + b)
    return x_best, S.point(x_best, guess)


def run_factor(ctx, factor, xs, edge_rays, level, log):
    """The grid for one factor, its validation checks, its sum-line edge endpoints and its refined maximum."""
    key = rg.key_of(factor)
    S = Sumline(ctx, factor)
    n = len(xs)
    jac_before = BUDGET["jacobians"]
    start = rg.profile(ctx, float(xs[0]), -float(xs[0]), factor)
    pts, nus = [], []
    for k in range(n):
        x = float(xs[k])
        if k == 0:
            guess = start["x"]
        elif k == 1:
            guess = nus[0]
        else:
            guess = nus[-1] + (x - xs[k - 1]) * (nus[-1] - nus[-2]) / (xs[k - 1] - xs[k - 2])
        pt = S.point(x, guess)
        pts.append(pt)
        nus.append(pt["nu"])
        if (k + 1) % 1500 == 0:
            log("  %s: %d of %d grid points" % (key, k + 1, n))

    checks = [(key + " start profile F", abs(pts[0]["F"] - start["chi2"]), TOL_PROFILE)]
    for label, k in (("middle", n // 2), ("end", n - 1)):
        x = float(xs[k])
        prof = rg.profile(ctx, x, -x, factor)
        checks.append((key + " " + label + " profile F", abs(pts[k]["F"] - prof["chi2"]), TOL_PROFILE))
    mid = n // 2
    x_mid = float(xs[mid])
    objective = rg.make_objective(ctx, x_mid, -x_mid, factor)
    checks.append((key + " residual vs make_objective", abs(pts[mid]["F"] - objective(pts[mid]["nu"])), TOL_OBJECTIVE))
    up = S.solve(x_mid + ENVELOPE_H, pts[mid]["nu"])
    dn = S.solve(x_mid - ENVELOPE_H, pts[mid]["nu"])
    fd_slope = (up[2] - dn[2]) / (2.0 * ENVELOPE_H)
    env = abs(fd_slope - pts[mid]["dFdx"]) / max(1.0, abs(pts[mid]["dFdx"]))
    checks.append((key + " envelope identity", env, TOL_ENVELOPE))
    J_mid = S.jacobian(pts[mid]["nu"], x_mid)
    D_mid = S.slope(pts[mid]["nu"], x_mid)
    cols2 = list(pts[mid]["free2"])
    beta = np.linalg.lstsq(J_mid[:, cols2], D_mid, rcond=None)[0]
    s2_lstsq = float(np.linalg.norm(D_mid - J_mid[:, cols2] @ beta))
    checks.append((key + " projection by least squares", abs(s2_lstsq - pts[mid]["s2"]), TOL_PROJECTION))

    F = np.array([p["F"] for p in pts])
    s2 = np.array([p["s2"] for p in pts])
    s3 = np.array([p["s3"] for p in pts])
    dF = np.array([p["dFdx"] for p in pts])
    stat_max = max(p["stat"] for p in pts)
    checks.append((key + " stationarity", stat_max, TOL_STATIONARY))
    box_active = sum(1 for p in pts if len(p["free2"]) < 2 or len(p["free3"]) < 3)

    i_star = int(np.argmax(s2))
    x_ref, pt_ref = refine_argmax(S, float(xs[max(i_star - 1, 0)]), float(xs[min(i_star + 1, n - 1)]), nus[i_star])
    if pt_ref["s2"] >= s2[i_star]:
        sup, x_sup, nu_sup = float(pt_ref["s2"]), float(x_ref), pt_ref["nu"]
    else:
        sup, x_sup, nu_sup = float(s2[i_star]), float(xs[i_star]), nus[i_star]
    j3 = int(np.argmax(s3))

    edge = []
    for ray in edge_rays:
        x_e = float(ray["lo"]["w0"])
        idx = min(max(int(round((x_e - X_LO) / (xs[1] - xs[0]))), 0), n - 1)
        pe = S.point(x_e, nus[idx])
        edge.append(
            {
                "theta_deg": float(ray["theta_deg"]),
                "x": x_e,
                "in_interval": bool(X_LO <= x_e <= X_HI),
                "dchi2_lo_archive": float(ray["lo"]["dchi2"]),
                "F": float(pe["F"]),
                "s2": float(pe["s2"]),
                "s3": float(pe["s3"]),
            }
        )

    sample_idx = list(range(0, n, SAMPLE_EVERY))
    if sample_idx[-1] != n - 1:
        sample_idx.append(n - 1)
    return {
        "chi2_mle": None,
        "level_T": float(level),
        "sup_projected": sup,
        "argmax_x": x_sup,
        "argmax_nu": [float(v) for v in nu_sup],
        "grid_max_projected": float(s2[i_star]),
        "grid_argmax_x": float(xs[i_star]),
        "refined_projected": float(pt_ref["s2"]),
        "refined_argmax_x": float(x_ref),
        "sup_three_column": float(s3[j3]),
        "three_column_argmax_x": float(xs[j3]),
        "max_abs_dFdx": float(np.max(np.abs(dF))),
        "argmax_abs_dFdx_x": float(xs[int(np.argmax(np.abs(dF)))]),
        "max_F": float(F.max()),
        "min_F": float(F.min()),
        "fraction_grid_inside_level": float(np.mean(F <= level)),
        "stationarity_max": float(stat_max),
        "box_active_points": int(box_active),
        "min_singular_value_free2": float(min(p["sv2_min"] for p in pts)),
        "min_singular_value_free3": float(min(p["sv3_min"] for p in pts)),
        "nuisance_range": {
            "omega_m": [float(min(p["nu"][0] for p in pts)), float(max(p["nu"][0] for p in pts))],
            "h": [float(min(p["nu"][1] for p in pts)), float(max(p["nu"][1] for p in pts))],
            "omega_b": [float(min(p["nu"][2] for p in pts)), float(max(p["nu"][2] for p in pts))],
        },
        "edge_endpoints": edge,
        "samples": {
            "x": [float(xs[k]) for k in sample_idx],
            "F": [float(F[k]) for k in sample_idx],
            "s2": [float(s2[k]) for k in sample_idx],
            "s3": [float(s3[k]) for k in sample_idx],
            "dFdx": [float(dF[k]) for k in sample_idx],
        },
        "grid_points": n,
        "jacobian_evaluations": int(BUDGET["jacobians"] - jac_before),
        "profile_calls": PROFILE_EXPECTED,
        "checks": [{"name": name, "value": float(value), "bound": float(bound), "passed": bool(value <= bound)}
                   for name, value, bound in checks],
    }


def plan():
    return {
        "schema": SCHEMA,
        "status": "plan only: nothing was computed",
        "computed": False,
        "interval": {"x_lo": X_LO, "x_hi": X_HI, "points_per_factor": N_GRID},
        "factors": [rg.key_of(f) for f in rg.FACTORS],
        "jacobian_cap": JAC_CAP,
        "output_if_run": STATUS_PATH.name,
        "approval": "Director steer 12596: one untracked single-thread nice-19 grid check at zero spend, under the 668 guard",
    }


def run():
    BUDGET["jacobians"] = 0
    BUDGET["residuals"] = 0
    started = time.time()

    def log(text):
        print(text, flush=True)

    ctx = rg.setup()
    edge_source = gate.load_json_strict(EDGE_SOURCE)
    xs = np.linspace(X_LO, X_HI, N_GRID)
    chi_mle, level_f = {}, {}
    for f in rg.FACTORS:
        key = rg.key_of(f)
        chi_mle[key] = float(edge_source["factors"][key]["mle"]["chi2"])
        level_f[key] = chi_mle[key] + gate.DELTA_CHI2_THRESHOLD
    level = max(level_f.values())
    s_thr = L_TARGET / (2.0 * math.sqrt(level))

    factors, checks = {}, []
    for f in rg.FACTORS:
        key = rg.key_of(f)
        edge_rays = [r for r in edge_source["factors"][key]["rays"]
                     if r["edge"] and abs(r["lo"]["w0"] + r["lo"]["wa"]) <= 1e-9]
        edge_rays.sort(key=lambda r: r["theta_deg"])
        log("factor %s" % key)
        entry = run_factor(ctx, f, xs, edge_rays, level_f[key], log)
        entry["chi2_mle"] = chi_mle[key]
        checks.extend(entry.pop("checks"))
        factors[key] = entry

    failed = [c for c in checks if not c["passed"]]
    if failed:
        raise RuntimeError("validation failed: " + json.dumps(failed, sort_keys=True))

    keys = list(factors)
    best = max(keys, key=lambda k: factors[k]["sup_projected"])
    sup = factors[best]["sup_projected"]
    sup3 = max(factors[k]["sup_three_column"] for k in keys)
    max_F = max(factors[k]["max_F"] for k in keys)
    max_slope = max(factors[k]["max_abs_dFdx"] for k in keys)
    summary = {
        "sup_primary": sup,
        "argmax_factor": best,
        "argmax_x": factors[best]["argmax_x"],
        "level_T": level,
        "slope_threshold": s_thr,
        "margin_primary": s_thr - sup,
        "L_implied_primary": 2.0 * math.sqrt(level) * sup,
        "L_implied_at_max_F": 2.0 * math.sqrt(max_F) * sup,
        "sup_three_column": sup3,
        "margin_three_column": s_thr - sup3,
        "max_abs_dFdx_on_grid": max_slope,
        "max_abs_dFdx_factor": max(keys, key=lambda k: factors[k]["max_abs_dFdx"]),
        "jacobian_evaluations": BUDGET["jacobians"],
        "residual_evaluations": BUDGET["residuals"],
        "checks_passed": len(checks),
    }
    inputs = {}
    for name in ("design_gate.json", "verdict.py", "bao_model.py", "region_grid.py", "upper_left_rays_status.json"):
        inputs[name] = gate.sha256_of(HERE / name)
    for rel in ("data/desi_gaussian_bao_ALL_GCcomb_mean.txt", "data/desi_gaussian_bao_ALL_GCcomb_cov.txt"):
        inputs[rel] = gate.sha256_of(HERE / rel)
    result = {
        "schema": SCHEMA,
        "lane": "E-BAO",
        "stage": "sumline_slope_grid",
        "grid_run": True,
        "scope": "Numerics on a sum-line grid with golden-section refinement at each factor's maximum, for Open Limit 18. "
        "This is not a proof and grades nothing. The frozen files, the verdict and the region record are unchanged. "
        "The continuum part of Open Limit 18 stays open.",
        "interval": {"x_lo": X_LO, "x_hi": X_HI, "points_per_factor": N_GRID, "step": float(xs[1] - xs[0])},
        "method": {
            "residual": "R = [L^T (model - data); (omega_b - mean)/sd], cov_inv = L L^T, as make_objective",
            "slope": "dR/dw0 - dR/dwa at fixed nu, central difference, delta %g" % DELTA_X,
            "projection_primary": "free Omega_m and h columns (box edges dropped)",
            "projection_sensitivity": "free Omega_m, h and omega_b columns",
            "nuisance_solver": "Gauss-Newton with backtracking, central-difference Jacobian, linear predictor along x",
            "finite_difference_steps": [float(v) for v in FD_STEP],
            "nuisance_tolerance": NU_TOL,
        },
        "summary": summary,
        "factors": factors,
        "checks": checks,
        "inputs_sha256": inputs,
        "wall_seconds": round(time.time() - started, 1),
    }
    gate.dump_json_strict(result, STATUS_PATH)
    return result


def main(argv=None):
    args = sys.argv[1:] if argv is None else list(argv)
    if "--run" not in args:
        print(json.dumps(plan(), indent=2, sort_keys=True))
        return 0
    result = run()
    print(json.dumps(result["summary"], indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
