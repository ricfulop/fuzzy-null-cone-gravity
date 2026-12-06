"""Rebuild Stage 1 and the grade-driven outputs from the pinned inputs."""

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

# Allow isolated Python to import only the local replay modules.
sys.path.insert(0, str(Path(__file__).resolve().parent))

from controls import aule_control, dp0_control, pfv_control, rank_two_fixture
from inputs import HERE, Ancillary, read_mmns, sources
from screen import evaluate, records
from verdict import continuation, mark, phase, pilot, recommendation


def read(path):
    return json.loads(path.read_text())


def write(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def stages(inputs):
    anc = Ancillary(inputs["dkmmr"])
    mmns = read_mmns(inputs["mmns"])
    selected = {}
    for data in records(anc, mmns):
        item = evaluate(data)
        torus_classes = tuple(c["sign_class_bits"] for c in
                              item.get("orientifold", {}).get("candidate_torus_classes", []))
        key = ((item["physical_polytope_hash"], item["fan_hash"], torus_classes)
               if len(torus_classes) == 1 else (item["slot_phase"],))
        if key in selected:
            selected[key]["aliases"].append({"slot_phase": item["slot_phase"],
                "published_operator_rank": item["stabilization"]["published_charge_rank_before_quiver"],
                "Q_flux_reference": item["charge_margin"]["Q_flux_reference"],
                "GV_rows": item["periods"]["gv_rows_available"]})
        else:
            selected[key] = item
    phase_rows = list(selected.values())
    d2 = next(row for row in phase_rows if row["slot"] == "D2")
    d51 = next((row for row in d2["marks"] if row["ray"] == 51), None)
    negative_d51 = {"grade": "OPEN"}
    if d51 is not None:
        n = d2["stabilization"]["published_charge_rank_before_quiver"]
        # D51's relative component charge is absent from every total toric
        # divisor class of the original superpotential support.
        negative_d51 = {"ambient_support_rank": n, "target": d2["h11"],
                        "D51_split_count": d51["split_components"],
                        "D51_in_support": 51 in d2["stabilization"]["op_rays"],
                        "grade": "FAIL" if n < d2["h11"] and d51["split_components"] == 2 else "OPEN",
                        "scope": "48-dimensional leading support versus full H11, with relative mode prior to any new brane gauging"}
    negative_rank = next(({"phase": row["slot_phase"], "ray": m["ray"], "minor": m["restriction"]["minor"]}
                          for row in phase_rows for m in row["marks"]
                          if m["grades"]["restriction"] == "CERTIFIED_OBSTRUCTION"), None)
    return {"phases": phase_rows, "controls": {"compact_dp0": dp0_control(),
            "pfv": pfv_control(anc), "aule_mass": aule_control(mmns),
            "first_rank_obstruction": negative_rank, "K1_D51": negative_d51,
            "projective_bundle_control": rank_two_fixture()}}


def summarize(rows, gate):
    counts = Counter()
    phases = {}
    by_seed = {key: [] for key in gate["nominal_slots"]}
    walls = []
    for row in rows["phases"]:
        key = row["slot_phase"]
        verdict = phase([entry["grades"] for entry in row["marks"]], row["coverage_grade"])
        phases[key] = verdict
        by_seed[row["slot"]].append(verdict)
        counts["named_phase_records"] += 1 + len(row["aliases"])
        counts["deduplicated_phase_records"] += 1
        counts["reconstructed_phases"] += "fan" in row
        counts["marked_primes"] += len(row["marks"])
        for m in row["marks"]:
            counts[mark(m["grades"])] += 1
            wall = m["orientifold_contraction"]["wall"]
            if wall is not None:
                walls.append({"phase": key, "ray": m["ray"], "degree": wall["K_S_squared"],
                              "rank_upper_bound": m["stabilization"]["rank_upper_bound"],
                              "rank_target": row["h11"]-1})
    seed_verdicts = {slot: pilot(items) for slot, items in by_seed.items()}
    stage1 = pilot(list(seed_verdicts.values()))
    controls = rows["controls"]
    severity = {level: 0 for level in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")}
    severity["VERIFIED_PASS"] = sum((
        controls["compact_dp0"]["grade"] == "PASS",
        controls["pfv"]["pfv_algebra_grade"] == "PASS",
        controls["K1_D51"]["grade"] == "FAIL",
        controls["first_rank_obstruction"] is not None,
        controls["aule_mass"]["M02_mass_filter"] == "PASS",
    ))
    severity["OPEN"] = sum((stage1 == "INCOMPLETE", continuation(stage1) != "AUTHORIZED",
                            any(m["grades"]["charge_margin"] != "PASS"
                                for row in rows["phases"] for m in row["marks"]), True))
    dk_main = next((row for row in rows["phases"] if row["slot_phase"] ==
                    "5-113-4627-main/corrected"), None)
    if dk_main is not None:
        signs = dk_main.get("orientifold", {}).get("candidate_torus_classes", [])
        severity["MINOR"] = int(len(signs) == 1 and signs[0]["ordinary_o3_count"] != 48)
    return {"stage1": stage1, "stage2": continuation(stage1), "stage2_vacua_found": None,
            "seed_verdicts": seed_verdicts, "phase_verdicts": phases, "counts": dict(counts),
            "rank_one_point_walls": walls,
            "controls": controls, "severity": severity,
            "recommendation": recommendation(stage1, "OPEN"),
            "strict_tier_A_grade": "OPEN", "M02_grade": "OPEN", "C1_grade": "OPEN", "C2_grade": "OPEN"}


def handoff(results, gate):
    return {
        "track": "24G", "brief_sha256": gate["brief_sha256"], "base": gate["base"],
        "nominal_seed_slots": len(gate["nominal_slots"]),
        "unique_phase_records": results["counts"]["deduplicated_phase_records"],
        "reconstructed_phases": results["counts"].get("reconstructed_phases", 0),
        "toric_prime_marks": results["counts"].get("marked_primes", 0),
        "strict_stencil_obstructions": results["counts"].get("STRUCTURAL-OBSTRUCTION", 0),
        "numerical_point_contractions": len(results["rank_one_point_walls"]),
        "stage1_survivors": results["counts"].get("PASS", 0),
        "stage1_verdict": results["stage1"], "stage2_status": results["stage2"],
        "recommendation": results["recommendation"], "C1_grade": results["C1_grade"],
        "C2_grade": results["C2_grade"], "strict_tier_A_grade": results["strict_tier_A_grade"],
        "M02_grade": results["M02_grade"], "remote_spend_usd": gate["budget"]["remote_usd"],
        "later_stage_target": None, "later_stage_core_hours_recommended_now": 0,
    }


def validate_handoff(candidate, results, gate):
    expected = handoff(results, gate)
    if type(candidate) is not dict or set(candidate) != set(expected):
        raise ValueError("Wrong handoff fields")
    for key, value in expected.items():
        if candidate[key] != value or type(candidate[key]) is not type(value):
            raise ValueError(f"wrong handoff value for {key}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--out", type=Path, default=HERE)
    args = parser.parse_args()
    gate = read(HERE / "design_gate.json")
    rows = stages(sources(args.cache, args.download))
    results = summarize(rows, gate)
    args.out.mkdir(exist_ok=True, parents=True)
    write(args.out / "stage1_rows.json", rows)
    write(args.out / "results.json", results)
    write(args.out / "wave24_handoff.json", handoff(results, gate))
    print(results["stage1"], results["counts"], flush=True)


if __name__ == "__main__":
    main()
