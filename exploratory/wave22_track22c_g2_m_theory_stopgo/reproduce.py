"""Reproduce the Wave 22C literature tally, decision and exact arithmetic."""
import argparse
import csv
import json
from collections import Counter
from math import gcd
from pathlib import Path

from screen import verdict

HERE = Path(__file__).resolve().parent
SEVERITIES = ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")
REOPEN = (
    "A proven compact torsion-free full-holonomy marked ADE gauge locus "
    "with chiral codimension-seven enhancements and a specified Wilson-line "
    "or symmetry lift realizing breaking and doublet-triplet splitting."
)


def read_tsv(name):
    with (HERE / name).open(encoding="utf-8", newline="") as source:
        return list(csv.DictReader(source, delimiter="\t"))


def json_text(value):
    return json.dumps(value, ensure_ascii=False, allow_nan=False, indent=2) + "\n"


def exact_checks():
    involutions, fixed_tori, orbit_size = 3, 16, 4
    tori = involutions * fixed_tori // orbit_size
    transverse_weights, line_weights = (1, 4), (5, 10)
    degree = sum(transverse_weights + line_weights)
    isotropy = gcd(*line_weights)
    tens, antifundamentals, fundamentals = 3, 4, 2
    sigma = 1
    return {
        "joyce_a1_tori": tori,
        "joyce_resolved_b2": tori,
        "joyce_resolved_b3": 7 + 3 * tori,
        "barbuta_neck_a4_points": degree // line_weights[1],
        "barbuta_transverse_ade_rank": isotropy - 1,
        "barbuta_chart_character_sum_mod_5": sum(transverse_weights) % isotropy,
        "barbuta_weight_10_jump_codimension": 7 - 1,
        "local_su5_displayed_multiplicities": [tens, antifundamentals, fundamentals],
        "local_su5_displayed_antifundamental_index": antifundamentals - fundamentals,
        "local_su5_displayed_cubic_anomaly": tens + fundamentals - antifundamentals,
        "unbroken_z4_d5_charge": (5 * sigma - 4 // 2) % 4,
        "unbroken_z4_trilinear_rpv_charge": (5 * sigma) % 4,
        "residual_z2_d5_charge_from_z6": (5 * sigma - 6 // 2) % 2,
        "residual_z2_trilinear_rpv_charge_from_z6": (5 * sigma) % 2,
    }


def build_handoff():
    criteria = json.loads((HERE / "criteria.json").read_text(encoding="utf-8"))
    literature = read_tsv("literature.tsv")
    cases = [{key: row[key] == "1" for key in "abcd"} for row in read_tsv("candidates.tsv")]
    search_closed = True
    result = verdict(cases, search_closed=search_closed)
    reachability = criteria["reachability_erratum_33"]
    tally = Counter(row["severity"] for row in read_tsv("findings.tsv"))
    return {
        "track": criteria["track"],
        "core_link": criteria["core_link"],
        "base_sha": criteria["base_sha"],
        "freeze_sha": "4eb8e94987b5d6c0b1f3375c54337dca554447dd",
        "verdict": result,
        "recommendation": criteria["recommendation_map"][result].split()[0],
        "scope": "Bounded literature screen for the compact torsion-free AKK/Witten route",
        "search_closed": search_closed,
        "arxiv_ids_verified_by_alphaxiv": sum("alphaXiv" in row["verification_route"] for row in literature),
        "institutional_originals": sum("alphaXiv" not in row["verification_route"] for row in literature),
        "cases_screened": len(cases),
        "criterion_pass_counts": {key: sum(case[key] for case in cases) for key in "abcd"},
        "synthetic_go": verdict([reachability["synthetic_input"]], search_closed=True),
        "c1": "OPEN",
        "c2": "UNESTABLISHED",
        "c4_tier_a": "UNESTABLISHED",
        "c4_tier_b": "UNDECIDED",
        "gate_passes_earned": 0,
        "new_conditional_falsifiers": 0,
        "severity": {key: tally[key] for key in SEVERITIES},
        "exact_checks": exact_checks(),
        "reopen_on": REOPEN,
        "disposition_until_reopened": "Bank the scoped stop and defer routine follow-up.",
        "spend_remote_usd": 0,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Write the handoff file.")
    args = parser.parse_args()
    output = json_text(build_handoff())
    if args.write:
        (HERE / "wave23_handoff.json").write_text(output, encoding="utf-8")
    else:
        print(output, end="")


if __name__ == "__main__":
    main()
