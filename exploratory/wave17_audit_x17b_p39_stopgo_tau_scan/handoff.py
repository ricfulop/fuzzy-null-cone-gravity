"""Build the decision handoff from the independently checked output files."""
from fractions import Fraction
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE/name).read_text())


def build():
    independent = read("independent.json")
    sampling = read("sampling.json")
    bounds = read("all_bounds.json")
    hygiene = read("hygiene.json")
    cases = independent["cases"]
    lean = hygiene["lean"]
    rows = [r for poly in sampling["extended_rows"] for r in poly["new"]]
    fields = ("rank","smith","x_order","x_square","x_c2","chi_Y","lambda","tadpole")
    return {
        "verdicts":{"P39_stop_go":"OPEN","complement_reduction":"SCOPE-CHANGED",
                    "P39_unique_FRST_and_tau":"CONFIRMED",
                    "Sage_410_T2":"CONFIRMED","Sage_356_T0":"CONFIRMED","Sage_420_T2":"CONFIRMED",
                    "no_hit_tested_FRSTs":"SUPPORTED","no_hit_family_wide":"UNSUPPORTED"},
        "severity_tally":{"CRITICAL":0,"MAJOR":2,"MINOR":2,"VERIFIED_PASS":7,"OPEN":2},
        "P39_reduction":"S_Q in 3(H^4(Y,Z)/tors), S_Q=(Kbar-e1)e4",
        "cases":{idx:{"tau":r["opt"]["tau"],"J":r["opt"]["J"],
                      "h11_base":r["h11"],"K3":r["K3"],"c1c2":r["c1c2"],
                      **{k:r["lattice"][k] for k in fields}} for idx,r in cases.items()},
        "original_scan":bounds,"extended_family18":{"new_regular_classes":len(rows),
            "min_tau":str(min(Fraction(r["lb"]) for r in rows)),
            "count_le_26":sum(Fraction(r["lb"])<=26 for r in rows)},
        "replay":{"spot_matches":sum(r["matched"] for r in sampling["spot_replay"]),
                  "caught_JSON_mutations":sum(r["caught"] for r in hygiene["mutations"]),
                  "Lean_theorems":lean["base"]["theorem_count"],
                  "Lean_warnings":lean["base"]["warnings"],
                  "Lean_sorry":lean["base"]["sorry"],
                  "Lean_axioms":lean["base"]["axioms_union"],
                  "Lean_live_mutations":lean["live_mutations"]},
        "Wave18":{"fund_R1":False,"recommendation":"matter parity on Sage 410 T2",
                  "parity_probe":next(p for p in cases["410"]["parity_effectivity"]
                                      if (p["W2"],p["W3"])==(2,3)),
                  "next_computation":"shifted-integral vertical-flux feasibility on the explicit resolved parity top"},
    }


def canonical(data):
    return json.dumps(data,sort_keys=True,allow_nan=False)


if __name__=="__main__":
    (HERE/"handoff.json").write_text(json.dumps(build(),indent=2,allow_nan=False)+"\n")
