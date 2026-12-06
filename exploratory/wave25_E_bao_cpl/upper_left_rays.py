"""Fine ray set for Open Limit 18 of the D01 region (lane E-BAO, wave 25). Prepared, not run.

The stored 72-ray envelope (region_grid.py) does not reach the w0 + wa = 0 line in the upper-left corner. At factor 1.00 its
105 degree ray stays inside the level to t ~ 3.67, against a sum-line exit at t ~ 4.09, while its 100 and 110 degree rays
cross the level at t ~ 1.45 and t ~ 2.00. The level may therefore reach the line in a narrow sector between them. This file
refines the envelope over 99 to 107 degrees at 0.25 degree steps.

It calls the producer's ray_record and exit_distance unchanged, reads the MLE and its chi2 from region_grid_status.json,
checks the producer's inputs against that status, and reproduces the stored 100 and 105 degree rays before it trusts the new
ones. It grades nothing and changes no frozen file.

The default entry point is plan-only and computes nothing. The --run flag performs the bisection and writes
upper_left_rays_status.json. That run is an untracked single-thread local job at nice 19, and it needs the Director's
approval before it is launched.
"""

import json
import math
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import region_grid as rg  # noqa: E402
import verdict as gate  # noqa: E402

OUT_PATH = HERE / "upper_left_rays_status.json"
SCHEMA = "wave25-E-bao-cpl/upper-left-rays/v1"
SECTOR_DEG = (99.0, 107.0)  # the sector where the stored envelope leaves the level open toward the sum line
STEP_DEG = 0.25
N_RAYS = round(360.0 / STEP_DEG)  # 1440 directions, 0.25 degrees apart
CHECK_DEG = (100.0, 105.0)  # directions shared with the stored 72-ray set (k = 20 and 21): they must reproduce
CHECK_TOL = 1e-9  # slack on t and delta chi2 for the reproduction


def ray_indices():
    """The direction numbers of the sector at the fine step."""
    lo, hi = SECTOR_DEG
    return list(range(round(lo / STEP_DEG), round(hi / STEP_DEG) + 1))


def ray_at(ctx, factor, mle_xy, p_min, spread, k):
    """One fine ray: the producer's bisection along direction k of N_RAYS, unchanged."""
    return rg.ray_record(ctx, factor, mle_xy, p_min, spread, k, N_RAYS)


def load_mle(status):
    """The MLE, its chi2 and its start spread, as the producer stored them at each bracket factor."""
    out = {}
    for factor in rg.FACTORS:
        key = rg.key_of(factor)
        mle = status["factors"][key]["mle"]
        out[key] = {"w0": float(mle["w0"]), "wa": float(mle["wa"]), "chi2": float(mle["chi2"]), "spread": float(mle["spread"])}
    return out


def bisection_calls(t_exit):
    """Profile calls one ray makes at most: the admissible exit, then one per halving of the bracket down to BRACKET_TOL.
    For a ray that does not end inside the level, the count is exact."""
    calls, width = 1, t_exit
    while width > rg.BRACKET_TOL:
        width *= 0.5
        calls += 1
    return calls


def plan():
    """The sector, the directions and the profile-call count. Computes no profile and no ray."""
    status = gate.load_json_strict(rg.STATUS_PATH)
    ctx = rg.setup()
    mles = load_mle(status)
    factors, total = {}, 0
    for factor in rg.FACTORS:
        key = rg.key_of(factor)
        m = mles[key]
        calls = 0
        for k in ray_indices():
            theta = 2.0 * math.pi * k / N_RAYS
            t_exit = rg.exit_distance(ctx, (m["w0"], m["wa"]), math.cos(theta), math.sin(theta))
            calls += bisection_calls(t_exit)
        factors[key] = {"mle": {"w0": m["w0"], "wa": m["wa"], "chi2": m["chi2"]}, "profile_calls_upper_bound": calls}
        total += calls
    return {
        "schema": SCHEMA,
        "status": "plan only: nothing was computed",
        "sector_deg": list(SECTOR_DEG),
        "step_deg": STEP_DEG,
        "n_rays": N_RAYS,
        "ray_k": ray_indices(),
        "angles_deg": [360.0 * k / N_RAYS for k in ray_indices()],
        "check_deg": list(CHECK_DEG),
        "factors": factors,
        "profile_calls_upper_bound": total,
        "output_if_run": OUT_PATH.name,
        "approval": "untracked single-thread local job at nice 19; needs the Director's approval before launch",
    }


def check_against_stored(status, key, rays):
    """The fine rays at CHECK_DEG must reproduce the stored 72-ray records at the same directions."""
    stored = status["factors"][key]["rays"]
    checks = []
    for theta in CHECK_DEG:
        k_fine = round(theta / STEP_DEG)
        k_stored = round(theta * rg.N_RAYS / 360.0)
        new, old = rays[k_fine], stored[k_stored]
        ok = (
            abs(old["theta_deg"] - theta) < 1e-9
            and new["edge"] == old["edge"]
            and all(abs(new[side][field] - old[side][field]) <= CHECK_TOL for side in ("lo", "hi") for field in ("t", "dchi2"))
        )
        checks.append({"theta_deg": theta, "fine_k": k_fine, "stored_k": k_stored, "ok": bool(ok)})
    return checks


def run(out_path=OUT_PATH, log=print):
    """The bisection along every fine ray at every bracket factor. Refuses to run on changed producer inputs or on rays
    that do not reproduce the stored 72-ray records."""
    started = time.time()
    status = gate.load_json_strict(rg.STATUS_PATH)
    ctx = rg.setup()
    for name in rg.INPUTS:
        if gate.sha256_of(HERE / name) != status["inputs"][name]:
            raise RuntimeError("producer input changed since the D01 run: " + name)
    mles = load_mle(status)
    per, all_checks = {}, []
    for factor in rg.FACTORS:
        key = rg.key_of(factor)
        m = mles[key]
        mle_xy = (m["w0"], m["wa"])
        rays = {}
        for k in ray_indices():
            rays[k] = ray_at(ctx, factor, mle_xy, m["chi2"], m["spread"], k)
            if len(rays) % 8 == 0:
                log("factor %s rays %d of %d" % (key, len(rays), len(ray_indices())))
        checks = check_against_stored(status, key, rays)
        all_checks.extend(checks)
        if not all(c["ok"] for c in checks):
            raise RuntimeError("fine rays do not reproduce the stored rays at factor " + key + ": " + repr(checks))
        edges = [rays[k] for k in ray_indices() if rays[k]["edge"]]
        crossings = [rays[k] for k in ray_indices() if not rays[k]["edge"]]
        highest = max(crossings, key=lambda r: r["lo"]["t"]) if crossings else None
        per[key] = {
            "factor": factor,
            "mle": {"w0": m["w0"], "wa": m["wa"], "chi2": m["chi2"], "spread": m["spread"]},
            "rays": [rays[k] for k in ray_indices()],
            "edge_rays_deg": [r["theta_deg"] for r in edges],
            "edge_points_w0_wa": [[r["lo"]["w0"], r["lo"]["wa"]] for r in edges],
            "highest_crossing_theta_deg": highest["theta_deg"] if highest else None,
            "highest_crossing_t": highest["lo"]["t"] if highest else None,
        }
        log("factor %s done: %d edge rays of %d" % (key, len(edges), len(ray_indices())))
    out = {
        "schema": SCHEMA,
        "lane": "E-BAO",
        "stage": "upper_left_rays",
        "grid_run": True,
        "scope": "Diagnostic for Open Limit 18: the fine ray set in the upper-left sector of the D01 region. Nothing is graded; "
        "the frozen judge, the D01 status and the region record are unchanged.",
        "inputs": {name: gate.sha256_of(HERE / name) for name in ("upper_left_rays.py",) + tuple(rg.INPUTS)},
        "settings": {"sector_deg": list(SECTOR_DEG), "step_deg": STEP_DEG, "n_rays": N_RAYS, "check_deg": list(CHECK_DEG), "check_tol": CHECK_TOL},
        "checks": all_checks,
        "factors": per,
        "runtime_seconds": round(time.time() - started, 1),
    }
    gate.dump_json_strict(out, out_path)
    log("written " + out_path.name)
    return out


def main(argv=None):
    args = sys.argv[1:] if argv is None else list(argv)
    if "--run" in args:
        run()
    else:
        print(json.dumps(plan(), indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
