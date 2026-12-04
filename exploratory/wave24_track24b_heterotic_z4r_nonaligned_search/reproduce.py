"""Read-only exact replay and optional explicit V^g expansion."""
import argparse
from collections import Counter
from math import factorial, prod
import json
from pathlib import Path

from model24 import Model
from cones import Cone
from mass import Mass
from fixed import hidden_options, profile
from stabilizer import anomaly_characters, discrete_image, even_relaxation, parity_candidates
from targets import cover
from verify import verify
from verdict import class_grade, decide
from witness import check as check_witness
from fractions import Fraction as F

ROOT = Path(__file__).parent
GRADES = {
    "F01": "VERIFIED_PASS",
    "F02": "VERIFIED_PASS",
    "F03": "VERIFIED_PASS",
    "F04": "VERIFIED_PASS",
    "F07": "VERIFIED_PASS",
    "F05": "OPEN",
    "F06": "OPEN",
}


def read(name):
    def invalid(value):
        raise ValueError(f"Invalid JSON constant {value}")
    return json.loads((ROOT / name).read_text(), parse_constant=invalid)


def data():
    return [read(f"certificates/{kind}.json") for kind in ("R", "P")]



def fixed_strata_counts(run):
    cert = run["certificates"]
    multiplicity = Counter(lift["fixed_template"] for row in cert["fixed"] for lift in row["candidates"]
                           if "fixed_template" in lift)
    totals = Counter()
    dimensions = Counter()
    for template in cert.get("fixed_templates", []):
        weight = multiplicity[template["id"]]
        for row in template["classes"]:
            totals["after_Weyl"] += weight
            blocks = [f["centralizer_unitary_blocks"] for f in row["centralizer"]]
            orbit = prod(factorial(sum(b)) // prod(map(factorial, b)) for b in blocks)
            totals["labeled_axes"] += weight * orbit
            totals["nonaligned"] += weight * row["nonaligned"]
            if row["grade"] != "EXCLUDED-DFLAT":
                totals["DFLAT_nonaligned"] += weight * row["nonaligned"]
                dimensions[str(row["dim"])] += weight
    totals["expanded_projected_lifts"] = sum(multiplicity.values())
    return {"counts": dict(totals), "DFLAT_vg_dimensions": dict(dimensions)}

def results(runs, witness=None):
    entries = [{"kind": r["summary"]["kind"], "e": x["e"], "grade": x["grade"]}
               for r in runs for x in r["per_part"]]
    if witness is not None:
        row = next(x for x in entries if x["kind"] == "P" and x["e"] == witness["parity"]["e"])
        proof = witness["grades"]
        row["grade"] = class_grade(*(proof[key] for key in ("D1", "rank", "S1", "C2")))
    grades = [x["grade"] for x in entries]
    verdict = decide(grades)
    parts = sum(r["summary"]["target_parts"] for r in runs)
    open_parts = [{"kind": x["kind"], "e": x["e"]} for x in entries if x["grade"] == "OPEN"]
    eligible = sum(1 for x in grades if x.startswith("EXCLUDED-"))
    targets = [
        "hb2-h3/hb3-h2/hb4-h4/hb5-h5/hb6-h6/deltab1-delta1/deltab2-delta2/deltab3-delta3",
        "hb2-h3/hb3-h2/hb4-h4/hb5-h5/hb6-h6/deltab1-delta1/deltab2-delta3/deltab3-delta2",
    ]
    r = runs[0]
    r_grades = r["summary"]["grades"]
    controls = r["certificates"]["controls"]
    strict = "WITNESS_PENDING_AUDIT" if verdict == "WITNESS" else "NO_WITNESS"
    return {
        "verdict": verdict, "tracks": [r["summary"] for r in runs],
        "counts": dict(Counter(grades)), "coverage": [eligible, parts], "residual": open_parts,
        "fixed_strata": fixed_strata_counts(runs[1]),
        "controls": {
            "published": controls["published"], "aligned_R": len(controls["aligned_strata"]),
            "aligned_upper": [row["upper"] for row in controls["aligned_strata"]],
            "T1_T2": [{"target": name, "target_parts": r["matching_counts"][name],
                       "grade": "CERTIFIED_NULL" if r_grades == {"EXCLUDED-DFLAT": r["summary"]["target_parts"]}
                       else "OPEN"} for name in targets],
        },
        "findings": GRADES, "severity_tally": dict(Counter(GRADES.values())),
        "strict_tier_A": strict, "M02": "UNASSESSED",
        "witness": None if witness is None else {
            "grade": row["grade"], "rank_U1": witness["rank_U1"], "support_dim": witness["support_dim"],
            "Higgs_triplet_ranks": [witness["upper_marked_triplet_full"][2], witness["upper_marked_triplet_full"][1]],
            "parity_e": witness["parity"]["e"], "parity_order": witness["parity"]["order_on_reconstructed_fields"],
            "odd_theta4": witness["odd"]["theta4"],
            "gauge_equivalent_to_aligned": True,
        },
    }


def handoff(out):
    return {
        "track": "24B",
        "model": "Kappl et al., arXiv:1012.4574v1",
        "core_link": 3,
        "gate": "C2 with strict C4 tier A",
        "design_gate": "a3a58637a959ccd7642ceeb7d218cfc58fe10602",
        "verdict": out["verdict"],
        "recommendation": "REOPEN_PENDING_AUDIT" if out["verdict"] == "WITNESS" else "CLOSE_PER_D3",
        "scope": ["leading-order D-flatness", "F-flatness unchecked",
                  "C2 Higgs doublets and colour triplets", "X23D group and prescribed charges"],
        "coverage": out["coverage"],
        "counts": out["counts"],
        "fixed_strata_counts": out["fixed_strata"]["counts"],
        "residual_count": len(out["residual"]),
        "residual_file": "results.json",
        "controls": out["controls"],
        "strict_tier_A": out["strict_tier_A"],
        "M02": out["M02"],
        "witness": out["witness"],
        "witness_file": "certificates/witness.json",
        "spend_USD": 0,
        "publication": {"push": False, "pull_request": False},
        "decision_owner": "orchestrator",
    }


def check_handoff(payload, out):
    from verify import normalize
    assert normalize(payload) == normalize(handoff(out))


def annotations(model, mass, runs):
    anomaly = anomaly_characters(model)

    def record(active):
        es = discrete_image(model, active)
        return {"e_image": es,
                "theta4_counts": dict(Counter(str(sum(e[:3]) % 4) for e in es)),
                "R_relaxation": even_relaxation(mass, active),
                "mixed_anomaly_free_prescribed_parity": parity_candidates(model, active, anomaly)}
    return {
        "aligned_R": [{"seeds": g["seed"], **record(tuple(g["active"]))}
                      for g in runs[0]["certificates"]["controls"]["aligned_strata"]],
        "generic": [{"active": g["active"], **record(tuple(g["active"]))}
                    for r in runs for g in r["certificates"]["generic"] if g["D1"] == "PASS"],
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--summarize", action="store_true")
    parser.add_argument("--verify-witness", action="store_true")
    parser.add_argument("--fixed", nargs=3, metavar=("KIND", "PART_INDEX", "LIFT_INDEX"))
    args = parser.parse_args()
    runs = data()
    model = Model()
    cone = Cone(model)
    mass = Mass(model)
    if args.fixed:
        kind, part, lift = args.fixed
        part = runs[["R", "P"].index(kind)]["certificates"]["fixed"][int(part)]
        u = tuple(map(F, part["candidates"][int(lift)]["u"]))
        fixed = list(hidden_options(model, profile(model, part["e"], u)))
        values = [{"support": s, "dim": sum(map(len, s.values())),
                   "nonaligned": any(len(x) > 1 for x in s.values()),
                   "centralizer": c} for s, c in fixed]
        print(json.dumps(values, indent=2, allow_nan=False))
        return
    from verify import normalize
    witness = normalize(check_witness(model, cone, mass, read("certificates/odd_candidate_0.json"),
                                      runs[1]["certificates"]))
    if args.summarize:
        (ROOT / "certificates/witness.json").write_text(json.dumps(witness, indent=2, allow_nan=False,
                                                                   sort_keys=True) + "\n")
    else:
        assert witness == read("certificates/witness.json")
    if args.verify_witness:
        print(witness["grade"], witness["grades"])
        return
    output = results(runs, witness)
    payload = handoff(output)
    symmetries = annotations(model, mass, runs)
    if args.summarize:
        for path, obj in (("results.json", output), ("wave24_handoff.json", payload),
                          ("certificates/stabilizer.json", symmetries)):
            (ROOT / path).write_text(json.dumps(obj, indent=None if path.startswith("certificates/") else 2,
                                               sort_keys=True, allow_nan=False) + "\n")
        return
    for r in runs:
        kind = r["summary"]["kind"]
        verify(model, cone, mass, r, cover(model, kind))
    assert output == read("results.json")
    check_handoff(read("wave24_handoff.json"), output)
    assert symmetries == read("certificates/stabilizer.json")
    print(output["verdict"], output["coverage"])


if __name__ == "__main__":
    main()
