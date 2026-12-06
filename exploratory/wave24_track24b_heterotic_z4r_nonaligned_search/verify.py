"""Read-only certificate replay using integer/rational checks, with no LP/MILP."""
from collections import Counter
from fractions import Fraction as F

from model24 import HIGGS, TRIPLETS, dot, phase4, add
from mass import matching
from fixed import hidden_options, restricted, profile
from projected import append, kernels, lifts, neutral, split_indices
from strata import MARKED, MU
import exact as X


def normalize(obj):
    """Normalize tuple/list and JSON's string-key representations."""
    import json
    return json.loads(json.dumps(obj, allow_nan=False, sort_keys=True))


def dual_face(cone, indices, duals):
    for dual in duals:
        indices = cone.check(indices, dual)
    return indices


def verify_tree(model, cone, tree, starts):
    e = tree["e"]
    geo = tuple(-phase4(e, i.geo) % 4 for i in model.invariants)
    metric = tuple(dot(b, model.data["T"]) for b in model.basis)
    negative = {i for i, q in enumerate(cone.rows) if dot(q, metric) < 0}
    nodes = tree["nodes"]
    finite = set()
    visited = set()
    counts = Counter()

    def visit(i, h, rhs):
        node = nodes[i]
        assert node["h"] == normalize(h) and node["b4"] == list(rhs)
        if i in visited:
            return
        visited.add(i)
        grade = node["grade"]
        counts[grade] += 1
        if grade == "FINITE":
            assert len(h) == model.n
            points = lifts(h, rhs)
            assert len(set(points)) == len(points)
            assert all(all((4 * dot(r, point) - b) % 4 == 0 for r, b in zip(h, rhs))
                       for point in points)
            finite.update(points)
            return
        assert len(h) < model.n
        forbidden = {j for j, _, trans in kernels(h, cone.rows)
                     if dot(trans[-1], rhs + (geo[j],)) % 4}
        possible = tuple(j for j in range(len(cone.rows)) if j not in forbidden)
        keep = dual_face(cone, possible, node.get("face", []))
        if grade == "RANK":
            assert X.rank_q([cone.rows[j] for j in keep]) < 8
            return
        force_fi = not any(j in negative and append(h, cone.rows[j])[0] == h
                           for j in keep)
        branch = split_indices(h, keep, cone.rows, cone.rhs, force_fi, negative)
        if grade == "EMPTY_BRANCH":
            assert not branch
            return
        assert grade == "SPLIT" and branch and set(node["branches"]) == set(map(str, branch))
        for j in branch:
            h2, trans = append(h, cone.rows[j])
            b2 = tuple(dot(t, rhs + (geo[j],)) % 4 for t in trans)
            assert not any(b2[len(h2):])
            visit(node["branches"][str(j)], h2, b2[:len(h2)])

    assert len(tree["roots"]) == len(starts)
    for i, (h, rhs) in zip(tree["roots"], starts):
        visit(i, h, rhs)
    assert len(visited) == len(nodes)
    return finite, counts


def verify_generic(cone, mass, record):
    active = tuple(record["active"])
    if record["D1"] != "PASS":
        return
    scale = record["FI_power"]
    powers = record["invariant_powers"]
    assert type(scale) is int and scale > 0 and len(powers) == len(active)
    assert all(type(x) is int and x > 0 for x in powers)
    assert add([tuple(c * x for x in cone.rows[i]) for i, c in zip(active, powers)], cone.n
               ) == tuple(scale * x for x in cone.rhs)
    assert normalize(mass.stabilizer(active)) == [record["stabilizer_annihilator"], record["pivot_columns"]]
    edges = mass.upper(active)
    assert record["upper_pattern"] == ["/".join(p) for p in edges]
    assert record["upper"] == [len(matching(b, edges)) for b in (HIGGS, TRIPLETS)]
    chosen = []
    for key, powers in record["dressings"].items():
        pair = tuple(key.split("/"))
        assert mass.verify_dressing(pair, {int(i): p for i, p in powers.items()}, active)
        chosen.append(pair)
    assert record["lower"] == [len(matching(b, chosen)) for b in (HIGGS, TRIPLETS)]


def verify_supports(cone, mass, records):
    grades = {}
    for row in sorted(records, key=lambda r: len(r["active"])):
        active = tuple(row["active"])
        keep = dual_face(cone, active, row["duals"])
        assert keep == tuple(row["face"])
        assert active not in grades
        if X.rank_q([cone.rows[i] for i in keep]) < 8:
            grade = "EXCLUDED-DFLAT"
        elif keep != active:
            grade = grades.get(keep, "OPEN")
        else:
            edges = mass.upper(active)
            upper = [len(matching(b, edges)) for b in (MARKED, TRIPLETS, HIGGS)]
            assert upper == row["upper"]
            grade = "OPEN"
            if upper[0] < 5 or upper[1] < 3:
                grade = "EXCLUDED-C2"
            elif "branch_on_missing_invariant" in row:
                if "mu_dressed" in row:
                    assert MU in edges
                    used = {int(i): p for i, p in row["mu_dressed"].items()}
                    assert mass.verify_dressing(MU, used, active)
                    branch = sorted(used)
                elif "mu_signed_only" in row:
                    rows = tuple(mass.chars[i] for i in active) + mass.periods
                    vec = row["mu_signed_only"]
                    assert len(vec) == len(rows)
                    assert add([tuple(c * x for x in r) for c, r in zip(vec, rows)], mass.model.n + 9
                               ) == mass.targets[MU]
                    branch = [i for i, c in zip(active, vec) if c]
                else:
                    branch = set()
                    match = []
                    for key, powers in row["rank6"].items():
                        p = tuple(key.split("/"))
                        used = {int(i): c for i, c in powers.items()}
                        assert mass.verify_dressing(p, used, active)
                        branch.update(used)
                        match.append(p)
                    assert len(matching(HIGGS, match)) == 6
                    branch = sorted(branch)
                assert row["branch_on_missing_invariant"] == branch
                if all(grades.get(tuple(j for j in active if j != i), "OPEN") in
                       {"EXCLUDED-DFLAT", "EXCLUDED-C2"} for i in branch):
                    grade = "EXCLUDED-C2"
        assert row["grade"] == grade or row["grade"] == "OPEN"
        grades[active] = row["grade"]
    return grades


def verify(model, cone, mass, data, computed_cover):
    parts, groups, target = computed_cover
    count_by_pattern = {"/".join(a + "-" + b for a, b in k): v for k, v in target.items()}
    assert data["matching_counts"] == count_by_pattern
    cert = data["certificates"]
    grades = verify_supports(cone, mass, cert["subsupport"])
    generic = {tuple(row["active"]): row for row in cert["generic"]}
    for row in generic.values():
        verify_generic(cone, mass, row)
    projected = {tuple(x["e"]): x for x in cert["projected"]}
    fixed = {tuple(x["e"]): x for x in cert["fixed"]}
    per_part = {tuple(x["e"]): x for x in data["per_part"]}
    records_p, records_f = cert["projected_patterns"], cert["fixed_patterns"]
    templates = {x["id"]: x for x in cert.get("fixed_templates", [])}
    checked_templates = {}
    for records in (records_p, records_f):
        for i, record in enumerate(records):
            assert record["id"] == i
            keep = dual_face(cone, tuple(record["initial"]), record["duals"])
            assert keep == tuple(record["face"])
            assert X.rank_q([cone.rows[j] for j in keep]) == record["rank"]

    seen_parts = set()
    for i, e in enumerate(parts):
        roots = [(h, b) for h, phases in groups.items() for b, ids in phases.items() if i in ids]
        if not roots:
            continue
        seen_parts.add(e)
        candidates, node_counts = verify_tree(model, cone, projected[e], roots)
        entries = fixed[e]["candidates"]
        assert {tuple(map(F, r["u"])) for r in entries} == candidates
        counter = Counter()
        for r in entries:
            u = tuple(map(F, r["u"]))
            p = records_p[r["pattern"]]
            neutral_set = neutral(model, e, u)
            assert tuple(p["initial"]) == neutral_set
            if p["rank"] < 8:
                assert "fixed_template" not in r
                counter["excluded_projected"] += 1
                continue
            key = r["fixed_template"]
            phases = profile(model, e, u)
            template = templates[key]
            assert phases == tuple(map(F, template["phase"]))
            if key not in checked_templates:
                tally = Counter()
                for line, (support, cent) in zip(template["classes"], hidden_options(model, phases), strict=True):
                    assert line["support"] == normalize(support)
                    assert line["centralizer"] == normalize(cent)
                    assert line["dim"] == sum(map(len, support.values()))
                    assert line["nonaligned"] == any(len(s) > 1 for s in support.values())
                    f = records_f[line["fixed_pattern"]]
                    assert tuple(f["initial"]) == restricted(model, support, neutral_set)
                    active = tuple(f["face"])
                    grade = "EXCLUDED-DFLAT" if f["rank"] < 8 else grades.get(active, "OPEN")
                    assert line["grade"] == grade
                    if f["rank"] == 8:
                        assert active in generic
                    tally[grade] += 1
                checked_templates[key] = tally
            counter.update(checked_templates[key])
        part_grade = ("OPEN" if counter.get("OPEN") else "WITNESS" if counter.get("WITNESS") else
                      "EXCLUDED-C2" if counter.get("EXCLUDED-C2") else "EXCLUDED-DFLAT")
        assert per_part[e] == {"e": list(e), "grade": part_grade, "projected": len(candidates),
                               "proof_nodes": dict(node_counts), "count": dict(counter)}
    assert set(projected) == set(fixed) == set(per_part) == seen_parts
    assert set(checked_templates) == set(templates)
    summary = data["summary"]
    assert summary == {
        "kind": summary["kind"],
        "target_patterns": len(target),
        "target_parts": len(seen_parts),
        "grades": dict(Counter(r["grade"] for r in per_part.values())),
        "projected_lifts": sum(r["projected"] for r in per_part.values()),
        "totals": dict(sum((Counter(r["count"]) for r in per_part.values()), Counter())),
        "generic_supports": len(generic),
        "subsupport_proof_nodes": len(grades),
    }
