"""Rebuild evidence.json for Audit X21B.

Default (light, about 40 CPU seconds): recompute charges, the equality LP, the exhaustive
selection scan, anomalies, the Z3 classification, the C04 splitting and survivor Higgs loci,
the codimension-three orders, the P^3 S_Q pairings and the massive-branch Theta dimensions;
fold in the recorded heavy outputs (probe6_results.json, sweep_check.json, controls.json,
ks410_all.json, iiib_points.json, replay_21b.json, lean/mutations.json, ancestry.json).

--full additionally reruns the heavy jobs first (one at a time; about 2 CPU hours):
  python3 reproduce.py --full <clone_of_254adb9>
which runs sweep_check.py, probe6_run.py, ks410_all.py, controls.py --ks410, candidates.py,
iiib_points.py, lean_mutations.py, ancestry.py and replay_21b.py (the last two need git history
or the clone).  A fresh ks410_all.py run uses the lifting search directly, so it needs no
--only-undecided pass.
"""
import pathlib
import json
import os
import re
import subprocess
import sys
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
ENV = {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2", "TORCH_NUM_THREADS": "4",
       "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}
HEAVY = ["probe6_results.json", "sweep_check.json", "controls.json", "ks410_all.json", "candidates.json",
         "iiib_points.json", "replay_21b.json", os.path.join("lean", "mutations.json"), "ancestry.json"]


def s(x):
    return str(x) if isinstance(x, Fr) else x


def lean_tuples():
    src = pathlib.Path(os.path.join(HERE, "lean", "X21B.lean")).read_text(encoding="utf-8")
    out = {}
    for name in ("IA", "IIIA", "IIIBa", "IIIBb"):
        m = re.search(r"def " + name + r" : Ch := ⟨([^⟩]*)⟩", src)
        out[name] = tuple(int(x) for x in m.group(1).split(","))
    return out


def light():
    from anomalies import survivors_table
    from charges import MODELS, embeddings, equality_faces, min_hyper
    from discrete import survivors_z3
    from lattice import analyse
    from chow import P3
    from nonminimal import screen
    from scan import scan
    from splitting import c04_splitting, survivor_higgs_report
    from sweep_check import massive_theta_dim

    ev = {}
    emb = [(m, y) for m in MODELS for y in embeddings(m)]
    ev["embeddings"] = len(emb)
    ev["min_vYY"] = {f"{m} ({s(y[0])},{s(y[1])})": s(min_hyper(m, y)[0]) for m, y in emb}
    faces = [f for f in equality_faces() if f["has_equality"]]
    ev["equality_faces"] = [{"model": f["model"], "Y": [s(v) for v in f["Y"]],
                             "vertices": [[s(v) for v in x] for x in f["vertices"]],
                             "rays": [[s(v) for v in x] for x in f["rays"]], "forced_zero": f["forced_zero"]}
                            for f in faces]
    r = scan()
    ev["scan"] = {"assignments": r["assignments"], "stueckelberg_cases": r["stueckelberg_cases"],
                  "faces": [{"model": f["model"], "Y": [s(v) for v in f["Y"]], "assignments": f["assignments"],
                             "survivors": f["survivor_assignments"], "VEV_gcds": f["VEV_gcds"]}
                            for f in r["faces"]],
                  "survivors": [{"model": x["model"], "Y": [s(v) for v in x["Y"]],
                                 "loci": {k: ([t[0] for t in v] if k in ("Q", "u", "d", "L", "e") else v[0])
                                          for k, v in x["assignment"].items()},
                                 "charges_sixths": {k: (int(6 * v[0][2]) if k in ("Q", "u", "d", "L", "e")
                                                        else int(6 * v[2]))
                                                    for k, v in x["assignment"].items()},
                                 "ops": {k: sorted(set(int(c) for c in v)) for k, v in x["ops"].items()},
                                 "orders": x["orders"], "distinct_Higgs_loci": x["distinct_Higgs_loci"],
                                 "higgs_remnant_orders": x["higgs_orders"]} for x in r["survivors"]],
                  "survivors_with_distinct_Higgs_loci": sum(1 for x in r["survivors"] if x["distinct_Higgs_loci"])}
    r5 = scan(dim5=True)
    ev["scan_dim5"] = {"survivors": [[x["model"], [s(v) for v in x["Y"]], x["orders"]] for x in r5["survivors"]]}
    ev["anomalies"] = [{"model": a["model"], "Y": [s(v) for v in a["Y"]],
                        "values": {k: s(v) for k, v in a["anomalies"].items()},
                        "BL_fit": [s(v) for v in a["BL_fit"]] if a["BL_fit"] else None,
                        "discrete_n_mixed": a["discrete_n_mixed"]} for a in survivors_table()]
    ev["z3"] = survivors_z3({k: v for k, v in lean_tuples().items() if k.startswith("IIIB")})
    ev["lean_survivor_tuples"] = {k: list(v) for k, v in lean_tuples().items()}
    ev["c04_splitting"] = c04_splitting()
    ev["survivor_higgs"] = survivor_higgs_report()
    nm = screen()
    ev["nonminimal"] = {m: {"W2.W3": list(v["W2.W3"]), "nonminimal": v["nonminimal"],
                            "W2.W3.b1": list(v["codim3_W2W3"]["W2.W3.b1"])} for m, v in nm.items()}
    p3 = analyse(P3(), {"H": 3}, {"H": 3}, {"H": 2}, {})
    ev["P3_SQ"] = {"products": p3["products"], "pairings": list(p3["SQ_pairings"].values()), "gcd": p3["gcd_SQ_M"],
                   "SQ_self": p3["SQ_self"], "c2_SQ": p3["c2_SQ"], "wu_on_generators": p3["wu_on_generators"],
                   "S_Q_in_9M": p3["divisibility"][9]["in_dM"], "S_Q_in_3M": p3["divisibility"][3]["in_dM"],
                   "chi": p3["chi"], "gram_rank": p3["gram_rank"]}
    sw = json.loads(pathlib.Path(os.path.join(HERE, "sweep_check.json")).read_text(encoding="utf-8"))
    th = []
    for row in sw["rows"]:
        kb = [2, 2, 2] if len(row["base_cap"]) == 3 else [3, 2]
        W2, W3, al, be = row["input"]
        th.append(massive_theta_dim(kb, W2, W3, al, be))
    ev["theta_dims"] = {"P3": massive_theta_dim([4], [3], [3], [2], [0]), "product_rows": th,
                        "product_rows_with_theta": [i + 1 for i, t in enumerate(th) if t]}
    return ev


def heavy_summary():
    out = {}
    for f in HEAVY:
        p = os.path.join(HERE, f)
        out[f] = json.loads(pathlib.Path(p).read_text(encoding="utf-8")) if os.path.exists(p) else None
    p6 = out["probe6_results.json"]
    sw = out["sweep_check.json"]
    ks = out["ks410_all.json"]
    fails = lambda loc: sorted(int(p) for p, v in loc.items() if v.get("passing") == 0)
    def g0sq(block, chi):
        vs = block["vertical_screen"]
        g = Fr(vs["lambda0_sq"]) + Fr(vs["lambda0_c2"]) + Fr(vs["c2_sq"]) / 4
        return {"G0_squared": str(g), "tadpole_bound": str(Fr(chi) / 12), "inside_window": 0 <= g <= Fr(chi) / 12}

    summ = {
        "massless_glue_window": {"P3": g0sq(p6["P3"]["massless"], p6["P3"]["chi"]),
                                 "KS410_row0": g0sq(p6["KS410"]["massless"], p6["KS410"]["chi"])},
        "P3": {"rank_M": p6["P3"]["rank_M"], "chi": p6["P3"]["chi"],
               "lambda0_sq": p6["P3"]["massless"]["vertical_screen"]["lambda0_sq"],
               "c2_sq": p6["P3"]["massless"]["vertical_screen"]["c2_sq"],
               "lambda_in_M": p6["P3"]["massless"]["lambda_in_M_exists"],
               "vertical_candidate": p6["P3"]["massless"]["vertical_screen"]["vertical_integral_candidate_exists"],
               "massive_theta_dim": p6["P3"]["massive_theta_dim"]},
        "KS410_row0": {"rank_M": p6["KS410"]["rank_M"], "chi": p6["KS410"]["chi"], "row": p6["KS410"]["row"],
                       "certificate": p6["KS410"]["certificate"],
                       "curve_degrees": p6["KS410"]["curve_degrees_at_J_pos"],
                       "c2_squared": p6["KS410"]["c2_squared"], "massive_theta_dim": p6["KS410"]["massive_theta_dim"],
                       "massless_lambda0_sq": p6["KS410"]["massless"]["vertical_screen"]["lambda0_sq"],
                       "massless_failing_primes": fails(p6["KS410"]["massless"]["vertical_screen"]["local"]),
                       "massive_family_rank": p6["KS410"]["massive"]["vertical_screen"]["family_rank"],
                       "massive_p2": p6["KS410"]["massive"]["vertical_screen"]["local"]["2"],
                       "vertical_candidates": [p6["KS410"][b]["vertical_screen"]["vertical_integral_candidate_exists"]
                                               for b in ("massless", "massive")]},
        "rows_with_D2_Higgs_degree_positive": p6["rows_with_D2_Higgs_degree_positive"],
        "rows_with_survivor_loci": p6["rows_with_survivor_loci"],
        "sweep": {"rows": len(sw["rows"]),
                  "rational_consistent": sum(r["rational_consistent"] for r in sw["rows"]),
                  "phi_in_M_dual": sum(bool(r["phi_integral_on_M_exists"]) for r in sw["rows"]),
                  "lambda_in_M": sum(bool(r["lambda_in_M_exists"]) for r in sw["rows"]),
                  "vertical_candidates": sum(bool(r["vertical_integral_candidate_exists"]) for r in sw["rows"]),
                  "fail_at_2": sum(2 in fails(r["vertical_screen_local"]) for r in sw["rows"]),
                  "rows_failing_only_odd_primes": [i + 1 for i, r in enumerate(sw["rows"])
                                                   if 2 not in fails(r["vertical_screen_local"])],
                  "massive_rows": [i + 1 for i, r in enumerate(sw["rows"]) if r.get("massive")],
                  "massive_vertical_candidates": sum(bool(r["massive"]["vertical_integral_candidate_exists"])
                                                     for r in sw["rows"] if r.get("massive"))},
        "controls": out["controls.json"],
        "ks410_all": ks["summary"] if ks else None,
        "ks410_massive_candidate_rows": [r["index"] for r in ks["rows"]
                                         if r["massive"]["vertical_integral_candidate_exists"]] if ks else None,
        "ks410_massless_candidate_rows": [r["index"] for r in ks["rows"]
                                          if r["massless"]["vertical_integral_candidate_exists"]] if ks else None,
        "ks410_rerun_with_lifting": ks.get("rerun_with_lifting") if ks else None,
        "candidates": ({k: v for k, v in out["candidates.json"].items() if k != "rows"} | {
            "per_row": [{k: r[k] for k in ("index", "family_rank", "theta_nonzero_at_sample",
                                           "family_form_positive_definite_exact", "min_G4_squared_over_reals",
                                           "tadpole_bound_G4_squared", "search_mode", "points_scanned",
                                           "glue_window_points", "ellipsoid_volume_estimate", "window_count_over_volume",
                                           "family_form_numerator_digits_max", "reduced_form_eigenvalues_numerical",
                                           "tadpole_compatible_integral_points", "remnant_orders_at_tadpole_points",
                                           "points_passing_tadpole_and_remnant")}
                        for r in out["candidates.json"]["rows"]]}) if out["candidates.json"] else None,
        "iiib_points": {k: v for k, v in out["iiib_points.json"].items() if k != "examples"},
        "replay": {"baseline": out["replay_21b.json"]["baseline"]["summary"],
                   "after_restore": out["replay_21b.json"]["after_restore"]["summary"],
                   "handoff_mutations_caught": sum(m["caught"] for m in out["replay_21b.json"]["mutations"]),
                   "handoff_mutations": len(out["replay_21b.json"]["mutations"]),
                   "sweep_mutations_caught": sum(m["caught"] for m in out["replay_21b.json"]["sweep_mutations"]),
                   "sweep_mutations": len(out["replay_21b.json"]["sweep_mutations"])},
        "lean": {"baseline_exit": out[os.path.join("lean", "mutations.json")]["baseline"]["exit"],
                 "mutations": len(out[os.path.join("lean", "mutations.json")]["mutations"]),
                 "caught": sum(m["caught"] for m in out[os.path.join("lean", "mutations.json")]["mutations"]),
                 "axiom_lines": out[os.path.join("lean", "mutations.json")]["axiom_lines"]},
        "ancestry": out["ancestry.json"],
    }
    return summ


def run_full(clone):
    env = dict(os.environ, **ENV)
    jobs = [["sweep_check.py", os.path.join(clone, "exploratory", "wave21_track21b_rank_two_gauge_charge_parity",
                                            "product_sweep.json")],
            ["probe6_run.py"], ["ks410_all.py"], ["controls.py", "--ks410"], ["candidates.py"], ["iiib_points.py"],
            ["lean_mutations.py"], ["ancestry.py"], ["replay_21b.py", clone]]
    for j in jobs:
        print("running", " ".join(j), flush=True)
        subprocess.run([sys.executable, "-B", *j], cwd=HERE, env=env, check=True)


def main():
    ev = {"light": light(), "heavy": heavy_summary()}
    with open(os.path.join(HERE, "evidence.json"), "w") as fh:
        json.dump(ev, fh, indent=1, allow_nan=False, default=str)
    return ev


if __name__ == "__main__":
    if "--full" in sys.argv:
        run_full(sys.argv[sys.argv.index("--full") + 1])
    e = main()
    L = e["light"]
    print("embeddings", L["embeddings"], "equality faces", len(L["equality_faces"]),
          "assignments", L["scan"]["assignments"], "Stueckelberg", L["scan"]["stueckelberg_cases"],
          "survivors", len(L["scan"]["survivors"]), "distinct-Higgs survivors",
          L["scan"]["survivors_with_distinct_Higgs_loci"])
    print("heavy:", json.dumps({k: e["heavy"][k] for k in ("sweep", "ks410_all", "ks410_massive_candidate_rows")},
                               default=str))
