"""Create all headline and handoff fields from the frozen measured records."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256

from stage1 import ROOT, dump, open_frozen, read
from verdict import flux_grade, recommendation, stage1_grade, stage2_grade


def digest(name):
    return sha256((ROOT / name).read_bytes()).hexdigest()


def summaries(design,seeds,s1,s2):
    stage1 = stage1_grade(s1["seeds"],s1["control"]["passed"])
    stage2 = stage2_grade(stage1, s2["orome_flux_ray_rows"] if s2 else [],
                         s2["expected_orome_rows"] if s2 else 0)
    first = {}
    for seed in s1["seeds"]:
        rows = [row for row in seed["rows"] if flux_grade(row["checks"])=="PASS"]
        parity = [row for row in rows if row["all_even_K"]]
        first[seed["seed"]] = {
            "passes": len(rows), "through_L_plus_2": len(seed["rows"]),
            "Q_histogram": dict(sorted(Counter(int(F(row["Q"])) for row in seed["rows"]).items())),
            "minimum_Q": str(min(F(row["Q"]) for row in rows)) if rows else None,
            "all_even_K_passes": len(parity),
            "cone_open_to_L_plus_2": len(seed["cone_open_rows"]),
            "cone_open_to_L": sum(F(row["Q"])<=seed["limit"] for row in seed["cone_open_rows"]),
            "algebraic_pairs": seed["algebraic_pairs"],
            "bounded_scan_complete":seed["bounded_kernel_complete"],
            "seed_grade": stage1_grade([seed],s1["control"]["passed"]),
        }
    ray_summary={}
    for name,phase in seeds["orome"]["phases"].items():
        for mark in phase["marks"]:
            ray=str(mark["ray"])
            key=f"orome/{name}/{ray}"
            required = phase["h11"]-mark["r"]
            ray_summary[key] = {
                "r":mark["r"],"neutral_rank":mark["neutral_rank"],
                "neutral_rank_required":required,
                "neutral_rank_deficit":required-mark["neutral_rank"],
                "combined_rank_upper_bound":mark["r"]+mark["neutral_rank"],
                "nonabelian_and_global_FW_completion": "OPEN",
                "node_pair_rank_cap": s2["rays"][key]["local_numeric_lattice"][
                    "basis_sized_fractional_FI_rank_upper_bound"] if s2 else None,
            }
    budgets={name:{phase: [p["o3_count"],p["chi_o7"],p["L"]] for phase,p in seed["phases"].items()}
             for name,seed in seeds.items() if "phases" in seed}
    design_ok = set(first).issubset(design["geometry"]["seeds_in_order"]) and all(
        p[2]==design["tadpole"]["L"] for phases in budgets.values() for p in phases.values())
    findings=[
        ("F01","VERIFIED_PASS" if design_ok else "CRITICAL","Frozen phase and curvature records"),
        ("F02","VERIFIED_PASS" if s1["control"]["passed"] else "MAJOR","Published and negative PFV controls"),
        ("F03","VERIFIED_PASS" if stage1=="A2-PFV-FOUND" else "OPEN","Bounded PFV flux feasibility"),
        ("F04","MAJOR" if any(row["neutral_rank_deficit"]>0 for row in ray_summary.values()) else "VERIFIED_PASS",
         "All-three exclusion: exact deficit in every marked chamber"),
        ("F05","MAJOR" if stage2=="QUIVER-OBSTRUCTED" else "OPEN","Coupled rank upper bound on the marked stencil"),
        ("F06","OPEN","True compact three-form flux lattice and exotic orientifold sign choices"),
        ("F07","OPEN","Projected physical quiver, flavor bundles, anomaly and global Freed–Witten completion"),
        ("F08","OPEN","GV small-W₀, stabilized Kähler/open spectrum and all C1–C5 vacuum gates"),
        ("F09","OPEN","Aule geometry, general quiver completions and fluxes outside the frozen lattice"),
    ]
    if s1["control"]["records"]["aule"]["relaxed"]["K_prime"] != "17/5":
        findings.append(("F10","MINOR","Aule leading polynomial throat offset differs from the printed value"))
    severities=("CRITICAL","MAJOR","MINOR","VERIFIED_PASS","OPEN")
    tally={severity:sum(row[1]==severity for row in findings) for severity in severities}
    screenings = dict(Counter(row["grade"] for row in s2["orome_flux_ray_rows"])) if s2 else {}
    return {
        "verdicts": {"task0":"FROZEN" if design_ok else "INCOMPLETE",
                     "task1":stage1,"task2":stage2,"task3":recommendation(stage1,stage2)},
        "curvature":budgets,"stage1_seeds":first,"orome_alternatives":ray_summary,
        "quiver_orome_grade_counts":screenings,"quiver_aule_incomplete":len(s2["aule_flux_rows"]) if s2 else 0,
        "severity_tally":tally,"findings":[list(row) for row in findings],
        "gates": {"link3_C1":"OPEN","link3_C2":"OPEN","link3_C3":"OPEN",
                  "link3_C4_strict_tier_A":"OPEN","link3_C4_M02":"OPEN","link3_C5":"OPEN",
                  "link4_falsifier":"OPEN","GV_stage":"NOT_RUN"},
        "decision_scope": {
            "retire_K3a_seeds_triggered": stage1 in ("SEARCH-EXHAUSTED","STRUCTURAL-OBSTRUCTION"),
            "adopt_route_c_authority":"Gate ii",
            "remote_GV_authority":"Gate i",
        },
        "remote_usd":design["compute"]["remote_usd"],
    }


def handoff(summary, has_quiver):
    paths=["design_gate.json","pfv_stage1.json","results.json","gv_spec.md","sources.tsv",
           "inputs/period_geometry.json","reproduce.py","report.md"]
    if has_quiver:
        paths.append("quiver_stage2.json")
    return {
        "schema_version":1,"track":"24K","core_link":"3","route":"a2",
        "verdicts":summary["verdicts"],"curvature":summary["curvature"],
        "stage1_seeds":summary["stage1_seeds"],
        "orome_alternatives":summary["orome_alternatives"],
        "quiver_orome_grade_counts":summary["quiver_orome_grade_counts"],
        "quiver_aule_incomplete":summary["quiver_aule_incomplete"],
        "severity_tally":summary["severity_tally"],"gates":summary["gates"],
        "decision_scope":summary["decision_scope"],"remote_usd":summary["remote_usd"],
        "files":{name:digest(name) for name in paths},
    }


def run(make_handoff=False):
    d,seeds=open_frozen()
    s1=read("pfv_stage1.json")
    has_quiver=(ROOT/"quiver_stage2.json").exists()
    s2=read("quiver_stage2.json") if has_quiver else None
    if s2 and s2["stage1_sha256"]!=digest("pfv_stage1.json"):
        raise ValueError("Quiver evidence has the wrong frozen Stage 1 parent")
    result=summaries(d,seeds,s1,s2)
    dump("results.json",result)
    if make_handoff:
        dump("wave24_handoff.json",handoff(result,has_quiver))
    return result
