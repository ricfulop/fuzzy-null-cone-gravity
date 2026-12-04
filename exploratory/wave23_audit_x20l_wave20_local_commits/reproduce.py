"""Rebuild the exact audit outputs and the machine handoff."""
from argparse import ArgumentParser
from fractions import Fraction
import json
from pathlib import Path

from sympy import Rational

from anomalies import spectrum_check
from closure import c04_operators, charge_checks, deletions
from flux import base_flux, point_fibre, read_bases
from witness import jet_minor, point_jacobian

HERE = Path(__file__).resolve().parent


def json_value(value):
    if isinstance(value, (Fraction, Rational)):
        return int(value) if value.denominator == 1 else str(value)
    raise TypeError(f"Unsupported JSON value: {value!r}")


def dump(value):
    return json.dumps(value, indent=2, sort_keys=True, allow_nan=False, default=json_value) + "\n"


def independent(repo=None):
    bases = read_bases(repo)
    charges = charge_checks()
    return {
        "deletions": deletions(),
        "charges": charges,
        "C04_operators": c04_operators(),
        "rem310_anomalies": spectrum_check(charges["rem310_charges"]),
        "bases": {b["name"]: base_flux(b) | {"jet_minor": jet_minor(b)} for b in bases},
        "point_fibre": point_fibre()[0],
        "p_jacobian": point_jacobian(),
    }


def handoff(data, archived):
    charges = data["charges"]
    base_columns = ("K3", "h0_K", "K_BPF", "pairing", "tadpole_F0", "gram_rank",
                    "dimensions_Y_anomaly_massless_P")
    summaries = data["deletions"]["summary"]
    return {
        "audit": "X20L",
        "recommendations": {
            "09d4eb3": "PROMOTABLE-WITH-CORRECTIONS",
            "a82e93e": "PROMOTABLE-WITH-CORRECTIONS",
        },
        "catalog_polygon": "F9",
        "candidate": [3, 10],
        "C04": {
            "noninherited_min_SM_ratio": str(min(
                row["ratio"] for row in charges["C04_mixes"]
                if row["mix"] != (1,0) and row["sm_doublet"] and row["generic_e_singlet"]
            )),
            "discrete_tuples":data["C04_operators"]["discrete_continuous"]["tuples"],
            "strict_survivors":data["C04_operators"]["discrete_continuous"]["strict"],
            "FN_tuples":sum(row["tuples"] for row in data["C04_operators"]["FN"].values()),
        },
        "deletions": summaries,
        "point_fibre": {
            "surface":"Hirzebruch F1",
            "c2_pairing":data["point_fibre"]["c2_dot_S"],
            "self_intersection":data["point_fibre"]["S_self"],
            "relative_charts":data["p_jacobian"]["relative_charts"],
            "characteristic_zero_strata":len(data["p_jacobian"]["p_strata_checked_over_Q"]),
            "G_unit_pairing":data["bases"]["P3"]["G_unit_dot_S"],
        },
        "tested_bases":{base:{k:row[k] for k in base_columns} for base,row in data["bases"].items()},
        "archived_handoff_escapes": {k:len(v["handoff_coverage"]["escaped"]) for k,v in archived.items()},
        "scope":{
            "deletions":"Inherited-hypercharge equality counts. Canonical C04 mixing checked separately.",
            "flux":"Three-family zero-chiral-exotic divisor-product flux in the canonical marked F9 chamber.",
            "link":"Core Link 3, Gates 1 and 2, scoped negative evidence.",
            "tier_A":"No viable witness in the audited constructions. The sunset stands.",
            "tier_B":"Unassessed.",
        },
        "remote_spend_usd":0,
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--repo",type=Path,help="Repository with the pinned Wave 18 base data")
    parser.add_argument("--check",action="store_true",help="Compare regenerated results to the reports")
    args = parser.parse_args()
    data = independent(args.repo)
    archived = json.loads((HERE / "archive_results.json").read_text())
    for name,obj in [("independent.json",data),("handoff.json",handoff(data,archived))]:
        target = HERE / name
        if args.check:
            assert target.read_text() == dump(obj), f"Mismatch in {name}"
        else:
            target.write_text(dump(obj),encoding="utf-8")


if __name__ == "__main__":
    main()
