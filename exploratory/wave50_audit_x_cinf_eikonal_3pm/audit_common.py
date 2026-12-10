"""Shared reductions for the W50-XCINF-EIKONAL audit.

Pure Python + NumPy. Nothing here imports or executes W49 code: the functions read committed JSON
(the decoded Spark payloads in results/spark/, the audit's local results, and W49's committed results
through `git show` at the audited merge commit) and reduce them to the quantities named in
design_gate.json. analysis.py (evidence) and repair_sets.py (F1-F123 inputs) both use these helpers,
so the two paths cannot drift apart.
"""
import json
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RESULTS = HERE / "results"
SPARK = RESULTS / "spark"
DESIGN = json.loads((HERE / "design_gate.json").read_text())
MERGE = DESIGN["audited"]["merged_main"]
W49_REL = "exploratory/wave49_cinf_eikonal_3pm_bridge"
MP_GEV = 2435360000000000000  # reduced Planck mass in GeV, as in W49 verdict.py and e1_spark.py
IDENTITY_TOL = 1e-12  # replica and iteration identities (floating-point exact up to rounding)


# ---------------------------------------------------------------- inputs
def git_bytes(rel, commit=MERGE):
    return subprocess.run(["git", "-C", str(REPO), "show", f"{commit}:{rel}"],
                          capture_output=True, check=True).stdout


def w49_json(rel):
    return json.loads(git_bytes(f"{W49_REL}/{rel}"))


def w49_design():
    return w49_json("design_gate.json")


def w49_masses():
    e2 = w49_design()["e2"]
    return list(e2["sub_ceiling_masses_over_mp"]), list(e2["heavy_masses_over_mp"])


def spark_rows(kind):
    return json.loads((SPARK / f"{kind}.json").read_text())["rows"]


def local_json(name):
    return json.loads((RESULTS / name).read_text())


def _same(a, b, tol=1e-12):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


# ---------------------------------------------------------------- P1 dense linear partial waves
def dense_pw_summary(rows):
    c = DESIGN["p1"]["dense_pw"]
    res = [r["result"] for r in rows]
    alphas = sorted(r["alpha"] for r in res)
    lo, hi = c["alpha_range"]
    counts = []
    for a0 in c["focus_alphas"]:
        wlo = max(lo, a0 * (1.0 - c["focus_halfwidth_rel"]))
        whi = min(hi, a0 * (1.0 + c["focus_halfwidth_rel"]))
        counts.append(sum(1 for a in alphas if wlo * (1 - 1e-12) <= a <= whi * (1 + 1e-12)))
    negs = [n for r in res for n in r["resolved_negs"]]
    return {
        "alpha_count": len(res),
        "focus_min_count": min(counts),
        "alpha_min": alphas[0],
        "alpha_max": alphas[-1],
        # spin caps reached at EVERY alpha (min over alpha of the per-alpha maximum)
        "max_integer_j": min(r["max_even_two_j"] for r in res) // 2,
        "max_half_two_j": min(r["max_odd_two_j"] for r in res),
        "entries_checked": sum(r["entries"] for r in res),
        "resolved_negatives": len(negs),
        "min_eigenvalue_plus_10err": min(r["min_lam_plus_10err"] for r in res),
        "details": {
            "focus_counts": dict(zip([str(a) for a in c["focus_alphas"]], counts)),
            "min_raw_eigenvalue": min(r["min_raw_lam"] for r in res),
            "max_even_two_j_any_alpha": max(r["max_even_two_j"] for r in res),
            "max_odd_two_j_any_alpha": max(r["max_odd_two_j"] for r in res),
            "resolved_negative_records": negs[:50],
        },
    }


def dense_pw_cross_ok(rows):
    return all(r["result"]["identical"] for r in rows), len(rows)


# ---------------------------------------------------------------- P1 species above the horizons
def _root_gev(root):
    return root["root"] if isinstance(root, dict) else None


def species_summary(rows, w49_e1, report_text):
    sh = DESIGN["p1"]["species_horizon"]
    by = {round(r["result"]["alpha"], 9): r["result"] for r in rows}
    table = []
    for alpha in sorted(by):
        res = by[alpha]
        roots = [_root_gev(x) for x in res["roots"]]
        signs = [(x.get("lower_sign"), x.get("upper_sign")) for x in res["roots"]]
        table.append({"alpha": res["alpha"], "levels": res["levels"], "roots_gev": roots, "signs": signs})
    probe = by[round(sh["probe_horizon_alpha"], 9)]
    ra, rb = (_root_gev(x) for x in probe["roots"][:2])
    resolved = bool(ra and rb and abs(rb - ra) / abs(rb) < sh["resolved_rel_shift"])
    root_over_mp = (rb if rb else 0.0) / MP_GEV
    hz = w49_e1["species"]["horizons"]
    binding_all = all(
        _same(v["binding_alpha_125"], float(k)) and _same(v["binding_alpha_250"], float(k)) for k, v in hz.items()
    )
    lines = report_text.splitlines()
    phrase = any(re.search(r"all-\$\\alpha\$|all-α|all-alpha", ln) and "ceiling" in ln for ln in lines)
    return {
        "root_1000_over_mp": root_over_mp,
        "root_1000_resolved": resolved,
        "binding_equals_horizon_all": bool(binding_all),
        "report_all_alpha_phrase": bool(phrase),
        "details": {
            "probe_alpha": sh["probe_horizon_alpha"],
            "probe_levels": probe["levels"],
            "probe_roots_gev": [ra, rb],
            "probe_rel_shift": abs(rb - ra) / abs(rb) if (ra and rb) else None,
            "tp_mass_over_mp": sh["tp_mass_over_mp"],
            "table": table,
        },
    }


# ---------------------------------------------------------------- P2 resolved model box
def box_summary(rows):
    cb = DESIGN["p2"]["box"]
    anchors = [a for r in rows for a in r["result"]["anchors"]]
    replica = max(r["result"]["kernel_replica_rel"] for r in rows)
    ident = max(a["iteration_identity_rel"] for a in anchors)
    tol = cb["resolution_rel_tol"]

    def is_w48(a):
        return any(_same(a["alpha"], w["alpha"]) and _same(a["mass"], w["mass_over_mp"])
                   and _same(a["b_over_rs"], w["b_over_rs"]) for w in cb["w48_anchors"])

    resolved = [a for a in anchors if a["resolution_rel"] <= tol]
    w48_all = [a for a in anchors if is_w48(a)]
    w48_res = [a for a in w48_all if a["resolution_rel"] <= tol]
    rem = []
    for a in resolved:
        d2 = a["delta_2pm_q"]
        rem.extend(abs(x - d2) / abs(d2) for x in a["re_remainder_diag"])
    neg_iter = [a for a in resolved if a["min_delay_iter_sub_plus_err"] < 0]
    neg_w49 = [a for a in resolved if a["min_delay_w49_minus_err"] <= 0]
    keep = ("alpha", "mass", "b_over_rs", "energy", "resolution_rel", "min_delay_iter_sub",
            "min_delay_iter_sub_plus_err", "min_delay_unsubtracted", "min_delay_w49", "min_delay_w49_minus_err",
            "delta_2pm_q", "delta_3pm", "delta0_abs_max", "delta0_im_abs_max", "delta_box_abs_max",
            "im_remainder_scaled_max", "im_remainder_scaled_min")
    return {
        "iteration_imaginary_verified": bool(ident <= IDENTITY_TOL and replica <= IDENTITY_TOL),
        "w48_anchors_resolved": len(w48_res),
        "anchors_resolved": len(resolved),
        "resolution_rel_max": max(a["resolution_rel"] for a in anchors),
        "w48_anchor_min_delay_iter_sub_plus_err": min(a["min_delay_iter_sub_plus_err"] for a in w48_all),
        "remainder_vs_2pm_rel_max": max(rem),
        "im_remainder_scaled_max": max(a["im_remainder_scaled_max"] for a in resolved),
        "details": {
            "anchors_total": len(anchors),
            "kernel_replica_rel_max": replica,
            "iteration_identity_rel_max": ident,
            "nodes": rows[0]["result"]["nodes"],
            "remainder_vs_2pm_rel_min": min(rem),
            "im_remainder_scaled_min": min(a["im_remainder_scaled_min"] for a in resolved),
            "resolved_iter_sub_negative": len(neg_iter),
            "resolved_w49_def_nonpositive": len(neg_w49),
            "w48_anchors": [{k: a[k] for k in keep} for a in w48_all],
            "anchors": [{k: a[k] for k in keep} for a in anchors],
        },
    }


# ---------------------------------------------------------------- P2 regulator variants and v0 control
def variants_summary(rows):
    creg = DESIGN["p2"]["regulator"]
    ir_names = {1e-10: "ir_mu2_1e-10", 1e-8: "ir_mu2_1e-8", 1e-6: "ir_mu2_1e-6", 1e-4: "ir_mu2_1e-4"}
    acc = {n: {"min_delay_plus_err": float("inf"), "points": 0, "min_delay": float("inf")} for n in creg["variants"]}
    v0 = {"min_delay_minus_err": float("inf"), "min_delay": float("inf"), "points": 0}
    ident = 0.0
    alphas = set()
    excluded = {n: [] for n in ir_names.values()}
    for r in rows:
        res = r["result"]
        mu2 = r["args"][1]
        alphas.add(res["alpha"])
        if res.get("excluded_pole"):
            excluded[next(v for k, v in ir_names.items() if _same(k, mu2))].append(res["alpha"])
        for name, recs in res["variants"].items():
            if mu2 is None:
                target = name
            else:
                target = next(v for k, v in ir_names.items() if _same(k, mu2))
            for rec in recs:
                if mu2 is None and name == "v0":
                    v0["min_delay_minus_err"] = min(v0["min_delay_minus_err"], rec["min_delay_minus_err"])
                    v0["min_delay"] = min(v0["min_delay"], rec["min_delay"])
                    v0["points"] += rec["points"]
                    continue
                a = acc[target]
                a["min_delay_plus_err"] = min(a["min_delay_plus_err"], rec["min_delay_plus_err"])
                a["min_delay"] = min(a["min_delay"], rec["min_delay"])
                a["points"] += rec["points"]
        if mu2 is None:
            ident = max(ident, res["identity_max_abs"])
    variants = {n: {"min_delay_plus_err": v["min_delay_plus_err"], "points": v["points"]} for n, v in acc.items()}
    return variants, v0, {
        "alphas": len(alphas),
        "v0_identity_max_abs": ident,
        "min_delay_by_variant": {n: v["min_delay"] for n, v in acc.items()},
        "excluded_pole_alphas": {n: sorted(v) for n, v in excluded.items()},
    }


def v0_control_summary(rows, w49_e2):
    """Reduce the v0 replay on W49's own alpha ladder and impact ladder to W49's committed minima."""
    sub, heavy = w49_masses()
    per_mass, sub_mode, heavy_mode = {}, None, None
    ident = 0.0
    alphas = sorted(r["result"]["alpha"] for r in rows)
    for r in rows:
        res = r["result"]
        ident = max(ident, res["identity_max_abs"])
        for rec in res["rows"]:
            key = f"{rec['mass']:.8f}"
            per_mass[key] = min(per_mass.get(key, float("inf")), rec["min_delay"])
            mode = rec["min_delay_by_mode"]
            if any(_same(rec["mass"], m) for m in sub):
                sub_mode = mode if sub_mode is None else [min(a, b) for a, b in zip(sub_mode, mode)]
            else:
                heavy_mode = mode if heavy_mode is None else [min(a, b) for a, b in zip(heavy_mode, mode)]
    grid = w49_e2["grid"]
    rel = []
    for key, val in grid["per_mass_min_delay"].items():
        rel.append(abs(per_mass[key] - val) / abs(val))
    for mine, ref in ((sub_mode, grid["sub_ceiling_min_delay_by_mode"]), (heavy_mode, grid["heavy_rungs_min_delay_by_mode"])):
        rel.extend(abs(a - b) / abs(b) for a, b in zip(mine, ref))
    w49_alphas = sorted({row[0] for row in w49_e2["rows"]})
    same_ladder = len(alphas) == len(w49_alphas) and all(_same(a, b) for a, b in zip(alphas, w49_alphas))
    reproduces = bool(same_ladder and set(per_mass) == set(grid["per_mass_min_delay"]) and ident <= IDENTITY_TOL)
    return reproduces, max(rel), {"alphas": len(alphas), "identity_max_abs": ident, "per_mass_min_delay": per_mass}


# ---------------------------------------------------------------- P2 dense W49-definition grid
def dense_e2_summary(rows):
    sub, heavy = w49_masses()
    all_rows, quad, pm = [], [], []
    per_alpha_masses = []
    for r in rows:
        res = r["result"]
        all_rows.extend(res["rows"])
        quad.extend(res["quad_errs"])
        pm.extend(res["pm_scope"])
        per_alpha_masses.append(sorted(row[1] for row in res["rows"]))
    expected = sorted(sub + heavy)
    masses_ok = all(len(m) == len(expected) and all(_same(a, b) for a, b in zip(m, expected)) for m in per_alpha_masses)
    is_sub = [any(_same(row[1], m) for m in sub) for row in all_rows]
    sub_rows = [row for row, s in zip(all_rows, is_sub) if s]
    heavy_rows = [row for row, s in zip(all_rows, is_sub) if not s]
    nmode = len(all_rows[0][6])
    return {
        "points": sum(row[3] for row in all_rows),
        "alpha_min": min(row[0] for row in all_rows),
        "alpha_max": max(row[0] for row in all_rows),
        "b_over_rs_min": min(row[4] for row in all_rows),
        "b_over_rs_max": max(row[5] for row in all_rows),
        "masses_ok": bool(masses_ok),
        "sub_min_delay_minus_err": min(row[7] for row in sub_rows),
        "heavy_min_delay_minus_err": min(row[7] for row in heavy_rows),
        "max_singular_excess": max(max(row[8]) for row in all_rows),
        "min_absorption_scaled": min(row[9] for row in all_rows),
        "quadrature_errors_max": max(quad),
        "quadrature_checks": len(quad),
    }, {
        "rows": all_rows,
        "quad": quad,
        "pm_scope_max": max(pm),
        "sub_min_delay_by_mode": [min(row[6][k] for row in sub_rows) for k in range(nmode)],
        "heavy_min_delay_by_mode": [min(row[6][k] for row in heavy_rows) for k in range(nmode)],
        "max_singular_excess_by_mode": [max(row[8][k] for row in all_rows) for k in range(nmode)],
        "near_horizon": sum(1 for row in all_rows if row[4] <= 1.0 + 1e-12),
        "energy_min": min(row[2] for row in all_rows if row[2] >= 0.01 * (1.0 - 1e-12)),
        "energy_max": max(row[2] for row in all_rows),
        "alphas": len(rows),
        "per_mass_min_delay": {f"{m:.8f}": min(min(row[6]) for row in all_rows if _same(row[1], m)) for m in expected},
    }


# ---------------------------------------------------------------- P2 ultra-fine boundaries
def boundary_records(rows):
    cb = DESIGN["p2"]["boundary"]
    out = []
    for r in sorted(rows, key=lambda x: x["result"]["alpha"]):
        res = r["result"]
        first = sorted(res["first"], key=lambda f: -f["h"])
        flags = [f["gap"] > cb["resolved_factor"] * f["err"] for f in first]
        resolved = [f for f, ok in zip(first, flags) if ok]
        ratios = [f1["gap"] / f0["gap"] for f0, f1, ok0, ok1 in zip(first[:-1], first[1:], flags[:-1], flags[1:])
                  if ok0 and ok1 and f0["gap"] > 0]
        out.append({
            "alpha": res["alpha"],
            "points": res["points"],
            "phase_gap_scaled": res["phase_gap_scaled"],
            "resolved_levels": len(resolved),
            "gap1_finest_resolved": resolved[-1]["gap"] if resolved else 0.0,
            "ratio_max_resolved": max(ratios) if ratios else 0.0,
            "gap1_max_all_levels": max(f["gap"] for f in first),
            "gap2_max": max(s["gap"] for s in res["second"]),
            "levels": [{"h": f["h"], "gap": f["gap"], "err": f["err"], "resolved": ok} for f, ok in zip(first, flags)],
            "second": res["second"],
            "ratios_resolved": ratios,
        })
    return out


def boundary_evidence(records):
    keys = ("alpha", "points", "phase_gap_scaled", "resolved_levels", "gap1_finest_resolved",
            "ratio_max_resolved", "gap1_max_all_levels", "gap2_max")
    return [{k: r[k] for k in keys} for r in records]


# ---------------------------------------------------------------- P2 trans-Planckian sweep
def tp_summary(rows, junction_rows):
    res = [r["result"] for r in rows]
    j = junction_rows[0]["result"]
    nmode = len(res[0]["min_delay_by_mode"])
    return {
        "points": sum(x["points"] for x in res),
        "alpha_max": max(x["alpha"] for x in res),
        "energy_max": max(x["energy"] for x in res),
        "min_delay_minus_err": min(x["min_delay_minus_fd_error"] for x in res),
        "max_singular_excess": max(max(x["max_singular_excess_by_mode"]) for x in res),
        "min_absorption_scaled": min(x["min_absorption_scaled"] for x in res),
        "quadrature_errors_max": max(x["quad_err"] for x in res),
        "quadrature_checks": len(res),
        "overlap_alpha1000": j["overlap_alpha1000"],
        "junction_phase_gap_scaled": j["phase_gap_scaled"],
        "junction_slope_gap_scaled": j["slope_gap_scaled"],
        "junction_slope_fd_err": j["slope_fd_err"],
    }, {
        "alpha_min": min(x["alpha"] for x in res),
        "energy_min": min(x["energy"] for x in res),
        "min_delay_by_mode": [min(x["min_delay_by_mode"][k] for x in res) for k in range(nmode)],
        "max_singular_excess_by_mode": [max(x["max_singular_excess_by_mode"][k] for x in res) for k in range(nmode)],
        "quad": [x["quad_err"] for x in res],
        "alphas": len(res),
    }


# ---------------------------------------------------------------- P3 coupled block and saddle
def coupled_summary(rows):
    sub, _ = w49_masses()
    recs = [(r["result"]["alpha"], m) for r in rows for m in r["result"]["masses"]]
    sub_min = min(m["w49_min"] for _, m in recs if any(_same(m["mass"], s) for s in sub))
    heavy_min = min(m["w49_min"] for _, m in recs if not any(_same(m["mass"], s) for s in sub))
    return {
        "points": sum(m["points"] for _, m in recs),
        "w49_def_min_minus_err": min(m["w49_min_minus_err"] for _, m in recs),
        "wigner_smith_min_plus_err": min(m["ws_min_plus_err"] for _, m in recs),
    }, {
        "ws_min": min(m["ws_min"] for _, m in recs),
        "w49_min": min(m["w49_min"] for _, m in recs),
        "w49_min_sub": sub_min,
        "w49_min_heavy": heavy_min,
        "pointwise_ws_negative_where_w49_positive": sum(m["ws_negative_where_w49_positive"] for _, m in recs),
        "max_rel_gap_ws_vs_w49": max(m["max_rel_gap_ws_vs_w49"] for _, m in recs),
        "alphas": len(rows),
    }


def saddle_summary(rows):
    res = rows[0]["result"]
    target = DESIGN["p3"]["theta_3pm_target_bJ"]
    used = [c for c in res["configs"] if c["used"]]
    pool = used if used else res["configs"]
    worst = max(pool, key=lambda c: abs(c["coeff_bJ"] - target))
    return {
        "coeff_bJ": worst["coeff_bJ"],
        "coeff_be": worst["coeff_be"],
        "coeff_sin": worst["coeff_sin"],
        "configs": len(used),
    }, {"worst_config": worst, "configs": res["configs"], "rule": res["rule"], "sigma_max": res["sigma_max"]}
