"""D01 region grid: the pre-registered BAO plus BBN region at each r_d bracket factor, with the G3 and G4 grades.

Lane E-BAO, wave 25. Read-only use of the frozen model and judge (bao_model.py, verdict.py): it changes no rule, record,
grade or amendment. It writes region_grid_status.json and region_grid_map.csv and nothing else. The run is an untracked
single-thread local job at nice 19, approved for G3 and G4 by the Director on the board (#9055); it writes no launch record.

Statistic (decisions.tsv D01; design_gate.json region_rule and nuisance): profile chi2 over (Omega_m, h, omega_b), with the
Gaussian BBN term on omega_b, on the 13 DR2 points. The sound horizon is h r_d, with r_d = f rd_fit(omega_b, Omega_m h^2 -
omega_nu, N_eff) at bracket factor f (A01), and Omega_r is taken at the sampled h (A07). delta chi2 is measured from the
minimum of the same profile over the prior box w0 in [-3, 1], wa in [-3, 2], w0 + wa < 0. The region is delta chi2 <= 5.991
(2 dof). LCDM (-1, 0) is inside iff its delta chi2 <= 5.991.

Frozen inputs, used as they stand: the DR2 rows and inverse covariance, the BBN prior, rd_fit, the E(a), observables and
Omega_r of bao_model and design_gate.json, the nuisance boxes, the four Nelder-Mead starts and simplex steps of
calibration_targets.G2b (A07), the coarse step, the 72 rays, the 0.005 bracket, the mle_agreement, the touch tolerance, the
invariance tolerance and the h interior box.

Declared here, not frozen by design_gate.json (see report.md, D01 grid section):
- Nelder-Mead options for the nuisance profile are those of calibrate_g2b.py (xatol 1e-10, fatol 1e-12). The continuous MLE
  over (w0, wa) is refined by Nelder-Mead from the best coarse-map node, with a 0.05 simplex and xatol 1e-6.
- The grid spec's "mle_starts: 4" is read as the four A07 nuisance starts run at the MLE and at every bracket endpoint, and
  "mle_agreement: 0.01" as the largest spread of their delta chi2 values. G4 grades that spread.
- The bracket is measured along unit-vector rays from the MLE, as a Euclidean length in (w0, wa).
- The touch test is |w0 - edge| <= 0.02 for the box edges and |w0 + wa| <= 0.02 on the sum line, in these coordinates.
"""

import csv
import math
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True

import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import bao_model as bm  # noqa: E402
import verdict as gate  # noqa: E402

STATUS_PATH = HERE / "region_grid_status.json"
MAP_PATH = HERE / "region_grid_map.csv"
SCHEMA = "wave25-E-bao-cpl/region-grid/v1"
MEAN_PATH = HERE / "data" / "desi_gaussian_bao_ALL_GCcomb_mean.txt"
COV_PATH = HERE / "data" / "desi_gaussian_bao_ALL_GCcomb_cov.txt"
G2B_STATUS_PATH = HERE / "calibration_g2b_status.json"
INPUTS = (
    "design_gate.json",
    "verdict.py",
    "bao_model.py",
    "region_grid.py",
    "calibration_g2b_status.json",
    "data/desi_gaussian_bao_ALL_GCcomb_mean.txt",
    "data/desi_gaussian_bao_ALL_GCcomb_cov.txt",
)
PROFILE_OPTIONS = {"xatol": 1e-10, "fatol": 1e-12, "maxiter": 20000, "maxfev": 40000}
MLE_OPTIONS = {"xatol": 1e-6, "fatol": 1e-8, "maxiter": 2000, "maxfev": 4000}
MLE_SIMPLEX = 0.05
N_RAYS = 72
BRACKET_TOL = 0.005
COARSE_DIAG = 0.05 * math.sqrt(2.0)  # half-diagonal of a coarse cell, the slack in the closure check
FACTORS = (0.99, 1.00, 1.01)
KEYS = ("0.99", "1.00", "1.01")
LCDM_KEY = "1.00"
LCDM = (-1.0, 0.0)
ZERO_TOL = 1e-9  # slack for the sign checks on delta chi2 measured from the MLE


def key_of(factor):
    return "%.2f" % factor


def setup():
    """The frozen inputs, read once. Each assertion checks that this file implements the frozen grid spec."""
    design = gate.load_json_strict(gate.DESIGN_PATH)
    grid, rule, bracket = design["grid"], design["region_rule"], design["r_d_bracket"]
    nr, prior, pre = design["neutrino_radiation"], design["prior_bbn"], design["calibration_targets"]["G2b"]["numerical_preconditions"]
    assert [key_of(float(f)) for f in bracket["factors"]] == list(KEYS)
    assert grid["keep"] == "w0 + wa < 0" and "72 rays" in grid["boundary"] and "0.005" in grid["boundary"]
    assert int(grid["mle_starts"]) == 4 and len(pre["nelder_mead_starts"]) == 4
    assert float(rule["delta_chi2_threshold"]) == gate.DELTA_CHI2_THRESHOLD
    assert tuple(float(v) for v in rule["lcdm_point"]) == LCDM
    rows = gate.read_mean_rows(MEAN_PATH)
    return {
        "design": design,
        "rows": rows,
        "zs": np.array([row[0] for row in rows], dtype=float),
        "labels": [row[2] for row in rows],
        "data": np.array([row[1] for row in rows], dtype=float),
        "cov_inv": bm.inverse_covariance(gate.read_covariance(COV_PATH)),
        "w0_lo": float(design["model"]["prior_box"]["w0"][0]),
        "w0_hi": float(design["model"]["prior_box"]["w0"][1]),
        "wa_lo": float(design["model"]["prior_box"]["wa"][0]),
        "wa_hi": float(design["model"]["prior_box"]["wa"][1]),
        "coarse_step": float(grid["coarse_step"]),
        "threshold": gate.DELTA_CHI2_THRESHOLD,
        "touch_tol": float(rule["touch_tolerance"]),
        "invariance": float(bracket["invariance_tolerance_delta_chi2"]),
        "h_interior": tuple(float(v) for v in bracket["h_interior_box"]),
        "mle_agreement": float(grid["mle_agreement"]),
        "om_lo": float(design["nuisance"]["omega_m_box"][0]),
        "om_hi": float(design["nuisance"]["omega_m_box"][1]),
        "h_lo": float(design["nuisance"]["h_box"][0]),
        "h_hi": float(design["nuisance"]["h_box"][1]),
        "omega_nu": nr["sigma_m_nu_ev"] / nr["omega_nu_per_ev"],
        "starts": [np.array(s, dtype=float) for s in pre["nelder_mead_starts"]],
        "steps": [float(s) for s in pre["nelder_mead_simplex_steps"]],
    }


def bao_fast(ctx, omega_m, p_mpc, orr, w0, wa):
    """bao_model.bao_vector, vectorised over the redshifts. validate() checks it against the frozen function."""
    nodes, weights = bm._gauss_legendre(bm.GL_ORDER)
    zs = ctx["zs"]
    zz = 0.5 * zs[:, None] * (nodes[None, :] + 1.0)
    ic = 0.5 * zs * np.sum(weights[None, :] / bm.e_of_z(zz, omega_m, orr, w0, wa), axis=1)
    ez = bm.e_of_z(zs, omega_m, orr, w0, wa)
    c = bm.C_OVER_100_MPC
    out = np.empty(len(zs), dtype=float)
    for k, label in enumerate(ctx["labels"]):
        if label == "DM_over_rs":
            out[k] = c * ic[k] / p_mpc
        elif label == "DH_over_rs":
            out[k] = c / (ez[k] * p_mpc)
        elif label == "DV_over_rs":
            out[k] = (c / p_mpc) * (zs[k] * ic[k] ** 2 / ez[k]) ** (1.0 / 3.0)
        else:
            raise ValueError("unknown BAO observable: " + label)
    return out


def make_objective(ctx, w0, wa, factor):
    """The D01 BBN-variant objective at fixed (w0, wa): chi2 over (Omega_m, h, omega_b), with the BBN term. It is the
    g2b_objective of verdict.py with the dark-energy parameters and the bracket factor added."""
    nr, rd_fit, prior = ctx["design"]["neutrino_radiation"], ctx["design"]["rd_fit"], ctx["design"]["prior_bbn"]

    def objective(x):
        om, h, omega_b = float(x[0]), float(x[1]), float(x[2])
        if not (ctx["om_lo"] <= om <= ctx["om_hi"] and ctx["h_lo"] <= h <= ctx["h_hi"]) or not (omega_b > 0.0):
            return gate.G2B_OUTSIDE
        omega_bc = om * h * h - ctx["omega_nu"]
        if not (omega_bc > 0.0):
            return gate.G2B_OUTSIDE
        r_d = factor * gate.rd_fit_mpc(omega_b, omega_bc, nr["n_eff"], rd_fit)
        orr = bm.omega_r(h, nr["omega_gamma_h2"], nr["n_eff"], nr["neutrino_energy_factor"])
        model = bao_fast(ctx, om, h * r_d, orr, w0, wa)
        pull = (omega_b - prior["omega_b_mean"]) / prior["omega_b_sd"]
        value = bm.chi2(model, ctx["data"], ctx["cov_inv"]) + pull * pull
        return value if math.isfinite(value) else gate.G2B_OUTSIDE

    return objective


def profile(ctx, w0, wa, factor):
    """Profile chi2 at (w0, wa): the best of the four A07 Nelder-Mead starts, and the spread of their values."""
    objective = make_objective(ctx, w0, wa, factor)
    runs = []
    for x0 in ctx["starts"]:
        simplex = np.array([x0] + [x0 + np.eye(3)[i] * ctx["steps"][i] for i in range(3)])
        res = minimize(objective, x0, method="Nelder-Mead", options=dict(PROFILE_OPTIONS, initial_simplex=simplex))
        runs.append((float(res.fun), np.asarray(res.x, dtype=float), bool(res.success)))
    values = [run[0] for run in runs]
    best = min(runs, key=lambda run: run[0])
    return {"chi2": best[0], "x": best[1], "spread": max(values) - min(values), "all_success": all(run[2] for run in runs)}


def admissible(ctx, w0, wa):
    return ctx["w0_lo"] <= w0 <= ctx["w0_hi"] and ctx["wa_lo"] <= wa <= ctx["wa_hi"] and w0 + wa < 0.0


def coarse_nodes(ctx, stride):
    """Grid nodes at the coarse step with w0 + wa < 0, as integer indices so the sum test is exact. The LCDM node is always
    kept, so the LCDM delta chi2 never falls below the coarse minimum (stride > 1 is for smoke tests only)."""
    step = ctx["coarse_step"]
    n_w0 = round((ctx["w0_hi"] - ctx["w0_lo"]) / step)
    n_wa = round((ctx["wa_hi"] - ctx["wa_lo"]) / step)
    k_sum = round(-(ctx["w0_lo"] + ctx["wa_lo"]) / step)
    everything = []
    for i in range(n_w0 + 1):
        for j in range(n_wa + 1):
            if i + j < k_sum:
                everything.append((round(ctx["w0_lo"] + i * step, 10), round(ctx["wa_lo"] + j * step, 10)))
    return [node for idx, node in enumerate(everything) if idx % stride == 0 or node == LCDM]


def refine_mle(ctx, factor, start):
    """Nelder-Mead in (w0, wa) from the best coarse node. Inadmissible points return a large value."""

    def g(v):
        w0, wa = float(v[0]), float(v[1])
        if not admissible(ctx, w0, wa):
            return 1.0e6
        return profile(ctx, w0, wa, factor)["chi2"]

    simplex = np.array([start, start + [MLE_SIMPLEX, 0.0], start + [0.0, MLE_SIMPLEX]])
    res = minimize(g, start, method="Nelder-Mead", options=dict(MLE_OPTIONS, initial_simplex=simplex))
    return np.asarray(res.x, dtype=float), float(res.fun), bool(res.success), int(res.nfev)


def exit_distance(ctx, mle, d0, d1):
    """Distance along the unit direction (d0, d1) from the MLE to the edge of the admissible set."""
    w0, wa = mle
    cands = []
    if d0 > 0.0:
        cands.append((ctx["w0_hi"] - w0) / d0)
    elif d0 < 0.0:
        cands.append((ctx["w0_lo"] - w0) / d0)
    if d1 > 0.0:
        cands.append((ctx["wa_hi"] - wa) / d1)
    elif d1 < 0.0:
        cands.append((ctx["wa_lo"] - wa) / d1)
    if d0 + d1 > 0.0:
        cands.append(-(w0 + wa) / (d0 + d1))
    return max(0.0, min(cands))


def near_edge(ctx, w0, wa):
    tol = ctx["touch_tol"]
    return (
        abs(w0 - ctx["w0_lo"]) <= tol
        or abs(w0 - ctx["w0_hi"]) <= tol
        or abs(wa - ctx["wa_lo"]) <= tol
        or abs(wa - ctx["wa_hi"]) <= tol
        or abs(w0 + wa) <= tol
    )


def ray_record(ctx, factor, mle, p_min, mle_spread, k, n_rays):
    """Bisect the level along ray k from the MLE. A ray whose admissible exit is still inside the level is an edge ray."""
    theta = 2.0 * math.pi * k / n_rays
    d0, d1 = math.cos(theta), math.sin(theta)
    t_exit = exit_distance(ctx, mle, d0, d1)

    def at(t):
        w0, wa = mle[0] + t * d0, mle[1] + t * d1
        prof = profile(ctx, w0, wa, factor)
        return {"t": t, "w0": w0, "wa": wa, "dchi2": prof["chi2"] - p_min, "spread": prof["spread"], "h": float(prof["x"][1])}

    end = at(t_exit)
    if end["dchi2"] <= ctx["threshold"]:
        return {"k": k, "theta_deg": math.degrees(theta), "edge": True, "t_exit": t_exit, "lo": end, "hi": end, "bracket": 0.0, "evals": 1}
    lo = {"t": 0.0, "w0": mle[0], "wa": mle[1], "dchi2": 0.0, "spread": mle_spread}
    hi = end
    evals = 1
    while hi["t"] - lo["t"] > BRACKET_TOL:
        mid = at(0.5 * (lo["t"] + hi["t"]))
        evals += 1
        if mid["dchi2"] <= ctx["threshold"]:
            lo = mid
        else:
            hi = mid
    return {"k": k, "theta_deg": math.degrees(theta), "edge": False, "t_exit": t_exit, "lo": lo, "hi": hi, "bracket": hi["t"] - lo["t"], "evals": evals}


def region_for_factor(ctx, factor, n_rays, stride, log):
    key = key_of(factor)
    thr = ctx["threshold"]
    nodes = coarse_nodes(ctx, stride)
    coarse = []
    for n, (w0, wa) in enumerate(nodes):
        prof = profile(ctx, w0, wa, factor)
        coarse.append({"w0": w0, "wa": wa, "chi2": prof["chi2"], "spread": prof["spread"]})
        if (n + 1) % 1000 == 0:
            log("factor %s coarse %d of %d" % (key, n + 1, len(nodes)))
    best = min(coarse, key=lambda c: c["chi2"])
    refined, refined_chi2, refine_ok, refine_nfev = refine_mle(ctx, factor, np.array([best["w0"], best["wa"]]))
    if refined_chi2 <= best["chi2"]:
        mle_w0, mle_wa, source = float(refined[0]), float(refined[1]), "refined from the best coarse node"
    else:
        mle_w0, mle_wa, source = best["w0"], best["wa"], "best coarse node (refinement did not improve)"
    mle_prof = profile(ctx, mle_w0, mle_wa, factor)
    p_min = mle_prof["chi2"]
    for c in coarse:
        c["dchi2"] = c["chi2"] - p_min
        c["inside"] = bool(c["dchi2"] <= thr)
    if min(c["dchi2"] for c in coarse) < -ZERO_TOL:
        raise RuntimeError("a coarse node lies below the MLE at factor " + key)
    lcdm_prof = profile(ctx, LCDM[0], LCDM[1], factor)
    lcdm_dchi2 = lcdm_prof["chi2"] - p_min
    if lcdm_dchi2 < -ZERO_TOL:
        raise RuntimeError("LCDM lies below the MLE at factor " + key)
    lcdm = {
        "delta_chi2": float(max(0.0, lcdm_dchi2)),
        "inside": bool(max(0.0, lcdm_dchi2) <= thr),
        "h": float(lcdm_prof["x"][1]),
        "omega_m": float(lcdm_prof["x"][0]),
        "omega_b": float(lcdm_prof["x"][2]),
        "spread": float(lcdm_prof["spread"]),
    }
    mle = (mle_w0, mle_wa)
    rays = []
    for k in range(n_rays):
        rays.append(ray_record(ctx, factor, mle, p_min, mle_prof["spread"], k, n_rays))
        if (k + 1) % 12 == 0:
            log("factor %s rays %d of %d" % (key, k + 1, n_rays))
    touches = any(near_edge(ctx, p["w0"], p["wa"]) for r in rays for p in (r["lo"], r["hi"]))
    touches = touches or any(near_edge(ctx, c["w0"], c["wa"]) for c in coarse if c["inside"])
    inside_nodes = [c for c in coarse if c["inside"]]
    beyond = 0
    sector = 2.0 * math.pi / n_rays
    for c in inside_nodes:
        dw0, dwa = c["w0"] - mle_w0, c["wa"] - mle_wa
        radius = math.hypot(dw0, dwa)
        theta = math.atan2(dwa, dw0) % (2.0 * math.pi)
        k0 = int(theta // sector) % n_rays
        bound = max(rays[k0]["hi"]["t"] if not rays[k0]["edge"] else rays[k0]["t_exit"], rays[(k0 + 1) % n_rays]["hi"]["t"] if not rays[(k0 + 1) % n_rays]["edge"] else rays[(k0 + 1) % n_rays]["t_exit"])
        if radius > bound + COARSE_DIAG:
            beyond += 1
    summary = {
        "factor": factor,
        "mle": {
            "w0": mle_w0,
            "wa": mle_wa,
            "chi2": float(p_min),
            "source": source,
            "refine_success": refine_ok,
            "refine_nfev": refine_nfev,
            "omega_m": float(mle_prof["x"][0]),
            "h": float(mle_prof["x"][1]),
            "omega_b": float(mle_prof["x"][2]),
            "spread": float(mle_prof["spread"]),
        },
        "lcdm": lcdm,
        "rays": rays,
        "touches_prior_box": bool(touches),
        "coarse": {
            "nodes": len(coarse),
            "inside": len(inside_nodes),
            "min_chi2": float(best["chi2"]),
            "inside_beyond_ray_sector": beyond,
        },
    }
    rows = [
        {"factor": key, "w0": c["w0"], "wa": c["wa"], "delta_chi2": c["dchi2"], "spread": c["spread"], "inside": c["inside"]}
        for c in coarse
    ]
    return summary, rows


def validate(ctx):
    """The fast BAO vector against the frozen one at random points, and the LCDM objective against the G2b record."""
    rng = np.random.default_rng(7)
    max_rel = 0.0
    for _ in range(200):
        om = rng.uniform(0.05, 0.95)
        p = rng.uniform(60.0, 160.0)
        orr = rng.uniform(1e-6, 1e-4)
        w0 = rng.uniform(-3.0, 1.0)
        wa = rng.uniform(-3.0, 2.0)
        frozen = bm.bao_vector(ctx["rows"], om, p, orr, w0, wa)
        fast = bao_fast(ctx, om, p, orr, w0, wa)
        max_rel = max(max_rel, float(np.max(np.abs(frozen - fast) / np.abs(frozen))))
    lcdm = profile(ctx, LCDM[0], LCDM[1], 1.0)
    g2b = float(gate.load_json_strict(G2B_STATUS_PATH)["fit"]["chi2_min"])
    diff = lcdm["chi2"] - g2b
    return {
        "fast_bao_max_relative_difference": max_rel,
        "lcdm_chi2_factor_1": float(lcdm["chi2"]),
        "g2b_chi2_min": g2b,
        "difference": float(diff),
        "pass": bool(max_rel <= 1e-12 and abs(diff) <= 1e-6),
    }


def grade_g3(ctx, per):
    lcdm = {k: per[k]["lcdm"]["delta_chi2"] for k in KEYS}
    h = {k: per[k]["lcdm"]["h"] for k in KEYS}
    dev = {k: lcdm[k] - lcdm[LCDM_KEY] for k in KEYS}
    inv_ok = all(abs(dev[k]) <= ctx["invariance"] for k in KEYS if k != LCDM_KEY)
    h_ok = all(ctx["h_interior"][0] <= h[k] <= ctx["h_interior"][1] for k in KEYS)
    return {
        "grade": "PASS" if (inv_ok and h_ok) else "FAIL",
        "lcdm_delta_chi2": lcdm,
        "deviation_from_1_00": dev,
        "tolerance": ctx["invariance"],
        "lcdm_h": h,
        "h_interior_box": list(ctx["h_interior"]),
        "invariance_ok": bool(inv_ok),
        "h_interior_ok": bool(h_ok),
    }


def grade_g4(ctx, per, n_rays):
    spreads = []
    resolved = True
    edges = 0
    for k in KEYS:
        spreads.append(per[k]["mle"]["spread"])
        if len(per[k]["rays"]) != n_rays:
            resolved = False
        for r in per[k]["rays"]:
            spreads.extend([r["lo"]["spread"], r["hi"]["spread"]])
            if r["edge"]:
                edges += 1
            elif r["bracket"] > BRACKET_TOL:
                resolved = False
    max_spread = float(max(spreads))
    agree = max_spread <= ctx["mle_agreement"]
    return {
        "grade": "PASS" if (resolved and agree) else "FAIL",
        "rays_per_factor": n_rays,
        "all_rays_resolved": bool(resolved),
        "edge_rays": edges,
        "bracket_tolerance": BRACKET_TOL,
        "max_start_spread_delta_chi2": max_spread,
        "agreement_tolerance": ctx["mle_agreement"],
    }


def region_record(per):
    return {
        "lcdm_inside_by_bracket": {k: bool(per[k]["lcdm"]["inside"]) for k in KEYS},
        "delta_chi2_lcdm_by_bracket": {k: float(per[k]["lcdm"]["delta_chi2"]) for k in KEYS},
        "touches_prior_box": bool(any(per[k]["touches_prior_box"] for k in KEYS)),
        "h_lcdm_by_bracket": {k: float(per[k]["lcdm"]["h"]) for k in KEYS},
        "H0_lcdm_by_bracket": {k: float(100.0 * per[k]["lcdm"]["h"]) for k in KEYS},
    }


def run(status_path=STATUS_PATH, map_path=MAP_PATH, n_rays=N_RAYS, stride=1, log=print):
    started = time.time()
    ctx = setup()
    validation = validate(ctx)
    log("validation " + repr(validation))
    if not validation["pass"]:
        raise RuntimeError("validation failed: " + repr(validation))
    per, map_rows = {}, []
    for factor in FACTORS:
        summary, rows = region_for_factor(ctx, factor, n_rays, stride, log)
        per[key_of(factor)] = summary
        map_rows.extend(rows)
        log("factor %s done: mle (%.6f, %.6f) chi2 %.6f" % (key_of(factor), summary["mle"]["w0"], summary["mle"]["wa"], summary["mle"]["chi2"]))
    g3 = grade_g3(ctx, per)
    g4 = grade_g4(ctx, per, n_rays)
    region = region_record(per)
    grades = dict(gate.compute_grades(ctx["design"])[0])
    grades["G3"] = g3["grade"]
    grades["G4"] = g4["grade"]
    verdict_class = gate.verdict(grades, region)
    status = {
        "schema": SCHEMA,
        "lane": "E-BAO",
        "stage": "D01_region_grid",
        "grid_run": True,
        "scope": "The pre-registered D01 region (BBN variant) with the r_d bracket. The verdict is the frozen verdict map applied to this region record, with G3 and G4 graded here. verdict.py is unchanged and still reports G3 and G4 PENDING.",
        "inputs": {name: gate.sha256_of(HERE / name) for name in INPUTS},
        "settings": {
            "n_rays": n_rays,
            "coarse_stride": stride,
            "bracket_tolerance": BRACKET_TOL,
            "profile_options": PROFILE_OPTIONS,
            "mle_options": MLE_OPTIONS,
            "mle_simplex": MLE_SIMPLEX,
            "nelder_mead_starts": [s.tolist() for s in ctx["starts"]],
            "nelder_mead_simplex_steps": ctx["steps"],
            "factors": list(FACTORS),
            "threshold": ctx["threshold"],
        },
        "validation": validation,
        "factors": per,
        "G3": g3,
        "G4": g4,
        "grades": grades,
        "region_record": region,
        "verdict": verdict_class,
        "runtime_seconds": round(time.time() - started, 1),
    }
    gate.dump_json_strict(status, status_path)
    with open(map_path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["factor", "w0", "wa", "delta_chi2", "spread", "inside"])
        writer.writeheader()
        for row in map_rows:
            writer.writerow({
                "factor": row["factor"],
                "w0": "%.10g" % row["w0"],
                "wa": "%.10g" % row["wa"],
                "delta_chi2": "%.12g" % row["delta_chi2"],
                "spread": "%.3g" % row["spread"],
                "inside": "1" if row["inside"] else "0",
            })
    log("verdict " + verdict_class)
    return status


def main():
    status = run()
    print(status["verdict"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
