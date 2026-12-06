"""Reproduce the 24F exact and numerical evidence from frozen source data.

Run via job.py, one subcommand at a time. See report.md for the full sequence.
"""
import argparse
from fractions import Fraction as Q
import resource
import time

from algebra import coefficient_draw, eliminate, generic_subset, load_terms
from model import Model, read, write
from solver import (abelian_and_orbit, certify, chart, d_representative, numeric_search,
                    system, ward_check)
from verdict import scoring


def eliminate_variant(model, polys, label):
    nmoduli = 6 if label == "V2" else 0
    generic = generic_subset(model, polys, nmoduli)
    draws = []
    if generic["deficit"] > 0:
        for seed in read("design_gate.json")["coupling_distribution"]["elimination_seeds"]:
            draw = coefficient_draw(seed, len(read("inputs/truncation.json")["rows"]),
                                    nmoduli, imaginary=False)
            item = eliminate(polys, generic["elimination_equations"], draw, nmoduli)
            item["seed"] = seed
            draws.append(item)
    write(f"solutions/{label}_elimination.json", {"incidence": generic, "rational_draws": draws})


def solve_variant(model, polys, label):
    from mass import verify_mass

    nmoduli = 6 if label == "V2" else 0
    _, quotient, reference = chart(model)
    seeds = read("design_gate.json")["coupling_distribution"]["seeds"]
    result = []
    for seed in seeds:
        trials = numeric_search(model, polys, seed, nmoduli)
        draw = coefficient_draw(seed, len(read("inputs/truncation.json")["rows"]), nmoduli)
        rows, _ = system(model, polys, draw, nmoduli, quotient, reference, laurent=True)
        certified = []
        for candidate in sorted(trials,key=lambda t:t["residual"]):
            if candidate["residual"] > read("design_gate.json")["search"]["residual_candidate"]:
                break
            cert = certify(rows, candidate, len(quotient))
            if cert is None:
                continue
            masses = verify_mass(model, quotient, reference, cert, seed)
            center = [tuple(map(Q,c)) for c in cert["center"]]
            dpoint, dres = d_representative(model, center, quotient, reference)
            certified.append({"start": candidate["start"], "Krawczyk": cert, "mass_ranks": masses,
                              "D_coordinates_center_numerical": [[v.real,v.imag] for v in dpoint],
                              "D_residual_center_numerical": dres,
                              "max_vev_over_Mstr_numerical": float(max(abs(dpoint)))})
        result.append({"seed": seed, "trials": trials, "certified": certified})
        write(f"solutions/{label}_search.json", result)


def aggregate(model, polys):
    from controls import run

    counts = abelian_and_orbit(model)
    ward_check(model,polys)
    controls = run()
    trunc = read("inputs/truncation.json")
    found = {tuple(core) for core,_ in trunc["rows"]}
    audited = {tuple(r["generator"].split("*")) for r in read("inputs/audited_sources.json")}
    assert found == audited
    # Model-independent replay: a nonzero coefficient of F_n1 at this point is enough
    # to prove generic failure. Each field factor is nonzero and the x/y rotations
    # leave the value of the contracted term unchanged.
    core, dress = next((tuple(c), d) for c,d in trunc["rows"] if c == ["n1"] and len(d) == 2)
    matter = model.witness["Dflat"]["norms_squared"]
    replay_sq = Q(1)
    for i in dress:
        for field in model.active[i]:
            replay_sq *= Q(matter[field])
    assert replay_sq > 0
    controls.update(replay={"D_exact_zero": True,"core":list(core),"F_monomial_squared_fi_units":str(replay_sq),
                            "generic_F_flat":False})
    grades = {"variants": {}, "inherited_tier_A":read("inputs/inherited_grades.json")["grades"]["TIER_A_OPERATORS"],
              "stage2":"OPEN","tier_B":"OPEN","M02":"OPEN"}
    summary = {}
    for label in ("V1","V2"):
        elimination = read(f"solutions/{label}_elimination.json")
        numeric = read(f"solutions/{label}_search.json")
        by_seed = []
        for row in numeric:
            boxes = row["certified"]
            complete = [b for b in boxes if set(b["mass_ranks"]) == {"doublets","triplets"}]
            by_seed.append({"interval":"PASS" if boxes else "OPEN",
                            "support":"PASS" if boxes else "OPEN",
                            "D":"PASS" if boxes else "OPEN",
                            "hypercharge":"PASS" if boxes and counts["u1_rank"]==8 else "OPEN",
                            "doublets":"PASS" if complete else "OPEN",
                            "triplets":"PASS" if complete else "OPEN"})
        grades["variants"][label] = {
            "draws":by_seed,
            "exact_elimination":"PASS" if any(d["unit"] for d in elimination["rational_draws"]) else "OPEN",
            "genericity":"PASS" if elimination["incidence"]["deficit"]>0 else "OPEN"}
        summary[label] = {
            "starts":sum(len(r["trials"]) for r in numeric),
            "best_residual_by_seed":[min(t["residual"] for t in r["trials"]) for r in numeric],
            "certified_draws":sum(bool(r["certified"]) for r in numeric),
            "best_certified_max_vev":min((b["max_vev_over_Mstr_numerical"] for r in numeric
                                         for b in r["certified"] if len(b["mass_ranks"])==2),
                                        default=None),
            "exact_unit_bases":sum(d["unit"] for d in elimination["rational_draws"]),
            "incidence":elimination["incidence"],
        }
    results = {"counts":counts, "controls":controls, "term_count":len(trunc["rows"]),
               "source_count":len(found),"grades":grades,"variants":summary,"verdict":scoring(grades)}
    write("results.json",results)
    write("wave24_handoff.json", make_handoff(results))


def make_handoff(results):
    return {"track":"24F","base":read("design_gate.json")["base"],"counts":results["counts"],
            "terms":{"cores":results["source_count"],"rows":results["term_count"]},
            "replay":results["controls"]["replay"],
            "variants":results["variants"],"verdict":scoring(results["grades"]),
            "limits":{"actual_worldsheet_couplings":False,"higher_order_tail_bounded":False,
                      "C1":False,"Link4":False,"remote_spend_USD":0}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["eliminate","search","aggregate","stage1"])
    parser.add_argument("variant",choices=["V1","V2"],nargs="?")
    args = parser.parse_args()
    started = time.monotonic()
    model = Model()
    polys = load_terms(model)
    if args.action == "stage1":
        for label in ("V1", "V2"):
            solve_variant(model, polys, label)
        for label in ("V1", "V2"):
            eliminate_variant(model, polys, label)
        aggregate(model, polys)
    elif args.action == "aggregate":
        aggregate(model,polys)
    elif args.action == "eliminate":
        eliminate_variant(model,polys,args.variant)
    else:
        solve_variant(model,polys,args.variant)
    ru = resource.getrusage(resource.RUSAGE_SELF)
    print(f"wall={time.monotonic()-started:.3f}s cpu={ru.ru_utime+ru.ru_stime:.3f}s")


if __name__ == "__main__":
    main()
