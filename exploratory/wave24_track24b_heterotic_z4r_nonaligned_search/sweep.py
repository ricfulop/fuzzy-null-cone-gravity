"""Deterministic remnant coverage. Computational proposals require exact replay."""
from collections import Counter
from fractions import Fraction as F
from time import process_time
import argparse
import json
from pathlib import Path

from cones import Cone
from fixed import hidden_options, profile, restricted
from mass import Mass
from model24 import Model
from targets import cover
from projected import run_discrete, neutral
from strata import Strata
from exact import rank_q
from verdict import class_grade, decide

ROOT = Path(__file__).parent


def write(name, obj, indent=None):
    (ROOT / name).write_text(json.dumps(obj, allow_nan=False, indent=indent, sort_keys=True) + "\n")


def sweep(kind, partial=None):
    model = Model()
    cone = Cone(model)
    mass = Mass(model)
    strata = Strata(cone, mass)
    from controls24 import aligned_controls
    controls = aligned_controls(model, mass)
    parts, groups, targets = cover(model, kind)
    rank = {}
    finite_patterns = {}
    fixed_patterns = {}
    projected_proofs = []
    fixed_results = []
    templates = {}
    per_part = []
    generic = {}
    elapsed = process_time()

    def classify(indices, mapping):
        if indices not in mapping:
            active, duals = cone.prune(indices)
            r = rank.setdefault(active, rank_q([cone.rows[i] for i in active]))
            row = {"initial": indices, "face": active, "duals": duals, "rank": r,
                   "id": len(mapping)}
            mapping[indices] = row
        return mapping[indices]

    for i, e in enumerate(parts):
        roots = [(h, b) for h, phases in groups.items() for b, ids in phases.items() if i in ids]
        if not roots:
            continue
        if partial is not None and len(per_part) >= partial:
            break
        root_ids, nodes, candidates, counts = run_discrete(model, cone, e, roots)
        projected_proofs.append({"e": e, "roots": root_ids, "nodes": nodes})
        counter = Counter()
        grades = []
        table = []
        for lift in sorted(candidates):
            indices = neutral(model, e, lift)
            proj = classify(indices, finite_patterns)
            row = {"u": [str(x) for x in lift], "pattern": proj["id"]}
            if proj["rank"] < 8:
                counter["excluded_projected"] += 1
            else:
                key = profile(model, e, lift)
                if key not in templates:
                    fixed = []
                    for support, cent in hidden_options(model, key):
                        initial = restricted(model, support, indices)
                        record = classify(initial, fixed_patterns)
                        active = record["face"]
                        if record["rank"] < 8:
                            grade = class_grade("OPEN", "FAIL", "OPEN", "OPEN")
                        else:
                            if active not in generic:
                                generic[active] = strata.generic(active)
                            grade = strata.certify(active)
                        fixed.append({
                            "support": support, "dim": sum(map(len, support.values())),
                            "nonaligned": any(len(s) > 1 for s in support.values()),
                            "centralizer": cent, "fixed_pattern": record["id"], "grade": grade,
                        })
                    templates[key] = (len(templates), fixed, Counter(f["grade"] for f in fixed))
                template, _, tally = templates[key]
                row["fixed_template"] = template
                grades.extend(tally)
                counter.update(tally)
            table.append(row)
        if not grades:
            grades = [class_grade("OPEN", "FAIL", "OPEN", "OPEN")]
        part_grade = "OPEN" if "OPEN" in grades else "WITNESS" if "WITNESS" in grades else (
            "EXCLUDED-C2" if "EXCLUDED-C2" in grades else "EXCLUDED-DFLAT")
        fixed_results.append({"e": e, "candidates": table})
        per_part.append({"e": e, "grade": part_grade, "projected": len(candidates),
                         "proof_nodes": dict(counts), "count": dict(counter)})
        if len(per_part) % 32 == 0:
            print(kind, len(per_part), "nodes", len(strata.nodes),
                  "part grades", Counter(r["grade"] for r in per_part),
                  "CPU sec", round(process_time() - elapsed, 1), flush=True)

    totals = dict(sum((Counter(p["count"]) for p in per_part), Counter()))
    counts = Counter(p["grade"] for p in per_part)
    safe = lambda p: {"/".join(a + "-" + b for a, b in k): v for k, v in p.items()}
    return {
        "summary": {"kind": kind, "target_patterns": len(targets), "target_parts": len(
            set().union(*(v for b in groups.values() for v in b.values()))),
            "grades": dict(counts), "projected_lifts": sum(p["projected"] for p in per_part),
            "totals": totals, "generic_supports": len(generic), "subsupport_proof_nodes": len(strata.nodes)},
        "matching_counts": safe(targets),
        "per_part": per_part,
        "certificates": {"controls": controls, "projected": projected_proofs, "fixed": fixed_results,
                         "projected_patterns": list(finite_patterns.values()),
                         "fixed_patterns": list(fixed_patterns.values()),
                         "fixed_templates": [{"id": i, "phase": [str(x) for x in key], "classes": f}
                                             for key, (i, f, _) in templates.items()],
                         "generic": [{"active": k, **v} for k, v in sorted(generic.items())],
                         "subsupport": [{"active": k, **v} for k, v in sorted(strata.nodes.items())]},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("kind", choices=("R", "P"))
    parser.add_argument("--partial", type=int)
    args = parser.parse_args()
    data = sweep(args.kind, args.partial)
    print(data["summary"], flush=True)
    if args.partial is None:
        write(f"certificates/{args.kind}.json", data)
