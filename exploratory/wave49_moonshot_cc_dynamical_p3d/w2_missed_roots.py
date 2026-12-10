"""Report-only rescan for W2 roots of |rho| = rho_L that the frozen 0.25-dex rows rule cannot bracket.

    python3 -B w2_missed_roots.py            # write results/w2_missed_roots.json
    python3 -B w2_missed_roots.py --check    # recompute and compare with the stored file (reproduce.py tolerances)

The frozen rows rule (w2_ckn_regulator.run_rho_profile) finds roots by bracketing sign changes of
ln|rho| - ln rho_L between adjacent points of the frozen kappa grid, so an even number of crossings inside one grid
cell is invisible to it.  This script rescans the naturalness window of every rho profile at STEP_DEX, bisects every
crossing with the module's own _bisect_root, and keeps the crossings that match no stored root row of the harvested
results.  Each missed root gets the module's own T1-T3 values (_tests) and T5 closure fit (RootClosure, t5_fit), and
the unchanged frozen reducer is re-run on the harvested W2 results with the missed root rows added, to show what the
label would be.  Nothing here feeds the frozen verdict: verdict.py reads only the gate-named results files.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import os
import sys
from pathlib import Path

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
             "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_var] = "4"

import numpy as np

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
OUT = RESULTS / "w2_missed_roots.json"
STEP_DEX = 2e-4
ROOT_MATCH_DEX = 1e-9


def _load(name: str):
    spec = importlib.util.spec_from_file_location(f"w49_missed_{name}", HERE / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _strict(path: Path):
    def reject(token):
        raise ValueError(f"non-finite constant {token} in {path.name}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=reject)


def _label_summary(lab: dict) -> dict:
    keys = ("label", "max_pass_natural_matched", "n_partial_rows", "n_breakthrough_rows", "n_dynamical_natural_matched_rows")
    return {k: lab[k] for k in keys}


def compute() -> dict:
    W = _load("w2_ckn_regulator")
    V = _load("verdict")
    gate = V.load_gate()
    res_path = RESULTS / W.RESULTS_NAME
    res = _strict(res_path)
    chi2_cpl = float(res["controls"]["chi2_cpl_ref"])
    fvp = W.f_vp_values()["abs_diff"]
    lo, hi = W.W2["naturalness_kappa_range"]
    xlo, xhi = math.log10(lo), math.log10(hi)
    n_pts = int(round((xhi - xlo) / STEP_DEX)) + 1
    xs = np.linspace(xlo, xhi, n_pts)
    grid = np.array(W.kappa_log_grid())

    by_key = {}
    for prof in res["profiles"]:
        by_key[(prof["class"], prof["shape"], prof["argument"], prof["gamma"], prof["dof"])] = prof

    aug = json.loads(json.dumps(res))
    aug_by_key = {(p["class"], p["shape"], p["argument"], p["gamma"], p["dof"]): p for p in aug["profiles"]}

    missed, stored_not_found = [], []
    n_scan_roots = n_stored_roots = n_profiles = 0
    for shape in W.SHAPES:
        for arg in W.ARGS:
            for gamma in W.GAMMAS:
                for dof in W.DOFS:
                    n_profiles += 1
                    la, _sg = W.ln_abs_rho(shape, arg, dof, np.array([W.kc_of(10.0 ** x, gamma) for x in xs]))
                    if np.any(np.isnan(la)):
                        raise RuntimeError(f"NaN in ln|rho| for {shape} {arg} {gamma} {dof}")
                    d = la - W.LN_RHO_L

                    def fun(x, shape=shape, arg=arg, gamma=gamma, dof=dof):
                        a, _ = W.ln_abs_rho(shape, arg, dof, np.array([W.kc_of(10.0 ** x, gamma)]))
                        return float(a[0]) - W.LN_RHO_L

                    scan = [W._bisect_root(fun, float(xs[i]), float(xs[i + 1]))
                            for i in range(n_pts - 1) if (d[i] >= 0) != (d[i + 1] >= 0)]
                    n_scan_roots += len(scan)
                    stored = [math.log10(r["kappa"]) for r in by_key[("UNIV", shape, arg, gamma, dof)]["rows"]
                              if r["root"] and xlo - 1e-12 <= math.log10(r["kappa"]) <= xhi + 1e-12]
                    n_stored_roots += len(stored)
                    for s in stored:
                        if not any(abs(s - x) <= ROOT_MATCH_DEX for x in scan):
                            stored_not_found.append({"shape": shape, "argument": arg, "gamma": gamma, "dof": dof,
                                                     "log10_kappa": s})
                    for x in scan:
                        if any(abs(s - x) <= ROOT_MATCH_DEX for s in stored):
                            continue
                        kappa = 10.0 ** x
                        kc = W.kc_of(kappa, gamma)
                        a, sgn = W.ln_abs_rho(shape, arg, dof, np.array([kc]))
                        rho = W.rho_value(float(a[0]), float(sgn[0]))
                        j = int(np.searchsorted(grid, x)) - 1
                        cell = [float(grid[j]), float(grid[j + 1])]
                        in_cell = sum(1 for y in scan if cell[0] <= y <= cell[1])
                        rec = {"shape": shape, "argument": arg, "gamma": gamma, "dof": dof, "kappa": kappa,
                               "log10_kappa": x, "k_c_GeV": kc, "rho_GeV4": rho, "grid_cell_log10_kappa": cell,
                               "scan_crossings_in_grid_cell": in_cell, "T5": None}
                        clo = W.RootClosure(shape, arg, dof, gamma, math.log(kc))
                        rec["closure_ok"] = bool(clo.ok)
                        t5_raw = None
                        if clo.ok:
                            fit = W.t5_fit(clo.e_func)
                            rec["t5_feasible"] = bool(fit["feasible"])
                            if fit["feasible"]:
                                t5_raw = {"chi2_min": fit["chi2_min"], "q0": fit["q0"]}
                                rec["T5"] = {"delta_chi2": fit["chi2_min"] - chi2_cpl, "q0": fit["q0"]}
                        rec["rows"] = {}
                        for cls in ("UNIV", "GRAV"):
                            raw = W._row(kappa, True, kc, rho, *W._tests(cls, shape, kc, fvp),
                                         None if t5_raw is None else dict(t5_raw))
                            row = {k: (rec["T5"] if k == "T5" else raw[k]) for k in W.ROW_KEYS}
                            prof = aug_by_key[(cls, shape, arg, gamma, dof)]
                            prof["rows"].append(row)
                            prof["rows"].sort(key=lambda r: (r["kappa"], r["root"]))
                            rec["rows"][cls] = {"T1_delta_a_e": row["T1_delta_a_e"],
                                                "T2_casimir_ratio": row["T2_casimir_ratio"], "T3_eta": row["T3_eta"]}
                        missed.append(rec)

    base_lab = V.w2_label(V.w2_metrics(res, gate))
    aug_metrics = V.w2_metrics(aug, gate)
    aug_lab = V.w2_label(aug_metrics)
    for rec in missed:
        for cls in ("UNIV", "GRAV"):
            hit = [r for r in aug_metrics["rows"]
                   if r["class"] == cls and r["shape"] == rec["shape"] and r["argument"] == rec["argument"]
                   and r["gamma"] == rec["gamma"] and r["dof"] == rec["dof"] and r["root"]
                   and r["kappa"] == rec["kappa"]]
            if len(hit) != 1:
                raise RuntimeError("added root row not found in the reducer output")
            rec["rows"][cls].update({"natural": hit[0]["natural"], "matched": hit[0]["matched"],
                                     "reducer_passes": hit[0]["passes"], "reducer_n_pass": hit[0]["n_pass"]})
    return {
        "description": "Report-only rescan of the W2 naturalness window for roots of |rho| = rho_L that the frozen "
                       "rows rule does not bracket; not read by verdict.py",
        "scan": {"window_log10_kappa": [xlo, xhi], "step_dex": STEP_DEX, "points": n_pts, "profiles": n_profiles,
                 "root_match_tol_log10_kappa": ROOT_MATCH_DEX},
        "chi2_cpl_ref": chi2_cpl,
        "natural_window_roots": {"stored": n_stored_roots, "scan": n_scan_roots, "missed": len(missed),
                                 "stored_not_found_by_scan": stored_not_found},
        "missed": missed,
        "frozen_reducer": {"harvested": _label_summary(base_lab), "with_missed_roots_added": _label_summary(aug_lab)},
        "inputs_sha256": {"results/" + W.RESULTS_NAME: _sha256(res_path), "w2_ckn_regulator.py": _sha256(HERE / "w2_ckn_regulator.py"),
                          "verdict.py": _sha256(HERE / "verdict.py"), "design_gate.json": _sha256(HERE / "design_gate.json")},
    }


def dumps(obj) -> str:
    return json.dumps(obj, indent=1, sort_keys=True, allow_nan=False, ensure_ascii=True) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args(argv)
    rec = json.loads(dumps(compute()))
    if not args.check:
        OUT.write_text(dumps(rec), encoding="utf-8")
        fr = rec["frozen_reducer"]
        print(f"wrote {OUT.name}: {len(rec['missed'])} missed roots; label {fr['harvested']['label']} -> "
              f"{fr['with_missed_roots_added']['label']}")
        return 0
    stored = _strict(OUT)
    cmp = _load("reproduce").Comparison()
    cmp.walk(rec, stored, "w2_missed_roots")
    s = cmp.summary(["w2_missed_roots"])
    print(f"w2_missed_roots check: {s['numeric_leaves']} leaves, max rel {s['max_rel_diff_physical']:.2e}, "
          f"optimizer {s['max_diff_optimizer']:.2e}, {s['n_failures']} failures")
    for f in s["failures"]:
        print("mismatch:", f)
    return 1 if s["n_failures"] else 0


if __name__ == "__main__":
    sys.exit(main())
