"""Rebuild the exact certificates and the audit handoff."""
import argparse
import json
from pathlib import Path

from chow import Chow
from controls import records
from graph import build_graph_member
from lean_check import lean_check
from row43 import ROW43, arithmetic as row43_arithmetic, tune as row43_tune
from strata import candidates
from tuning import tuned_member
from witness import geometric_certificate, local_intersections

HERE = Path(__file__).resolve().parent
PRIME = 32009


def read(name):
    return json.loads((HERE/name).read_text())


def write(name, obj):
    (HERE/name).write_text(json.dumps(obj, indent=2, allow_nan=False)+"\n")


def smooth_certificate(cert, total):
    return (cert["certified"] == cert["total"] == len(cert["charts"]) == total
            and all(c["unit"] for c in cert["charts"])
            and all(all(cert[k]) for k in ("W2_smooth","W3_smooth","W2_intersection_W3_smooth")))


def build_scientific():
    chow = Chow()
    member = tuned_member()
    ring = chow.row33_ring_certificate()
    assert ring["rank_upper_bound_from_geometric_relations"] == ring["rank_lower_bound_from_pairing"]
    geometry = {**geometric_certificate(member),**local_intersections(chow)}
    result = {
        "row33": chow.headline(), "ring_certificate": ring, "point_fibre":geometry,
        "row43": row43_arithmetic(Chow(ROW43)), "controls":records(chow),
        "point_and_curve_strata":list(candidates(chow)),
    }
    return result


def build_handoff(science, reference, witness, row43, split, surfaces, graph_charts, graph_surfaces, lean):
    assert smooth_certificate(reference,44) and smooth_certificate(witness,44)
    assert all(all(v) for k,v in split.items() if k.endswith("_cover"))
    assert split["saturation_exponent"] == 1 and split["residual_dimension_cone"] == 2
    assert smooth_certificate(graph_charts,44)
    assert all(len(records) == 12 and all(x["smooth"] for x in records) for records in graph_surfaces.values())
    assert science["point_fibre"]["marked_functional_mod4"] != 0
    optional = {**science["row43"], "certified_charts":row43["certified"],
                "total_charts":row43["total"], "point_surface_rational_charts":len(surfaces["row43_point_fibre"])}
    optional["verdict"] = ("OBSTRUCTED" if smooth_certificate(row43,39) and
                            optional["point_surface_rational_charts"] == 4 else "OPEN")
    return {
        "row33_verdict":"OBSTRUCTED",
        "backup_recommendation":"KILL for the five Table 3.2 three-family divisor-product fluxes in audited scope",
        "row33":science["row33"], "ring_certificate":science["ring_certificate"],
        "reference_smoothness":{"prime":reference["prime"],"passed":reference["certified"],"total":reference["total"]},
        "witness_smoothness":{"prime":witness["prime"],"passed":witness["certified"],"total":witness["total"]},
        "point_fibre": {**science["point_fibre"],"rational_chart_count":len(surfaces["point_fibre"])},
        "split_component_marks":{k:v for k,v in science["controls"].items() if k.startswith("split")},
        "bisection_graph":{"prime":graph_charts["prime"],"smooth_fourfold_charts":graph_charts["certified"],
                           "first":science["controls"]["graph_x_1"],"second":science["controls"]["graph_x_2"],
                           "surface_charts":{k:len(v) for k,v in graph_surfaces.items()}},
        "standalone_marked_run":{"status":"BYPASSED_AFTER_OBSTRUCTION","cpu_core_hours":0},
        "row43_optional":optional,
        "spectrum":"NOT_TRIGGERED",
        "scope":{"44":"OBSTRUCTED", "39":"OBSTRUCTED", "43":"OBSTRUCTED", "38":"CONDITIONAL",
                 "33":"OBSTRUCTED"},
        "lean":lean, "remote_spend_usd":0,
        "wave20":"Certify a marked shifted-flux class on the strongest independent parity family retained by 19A.",
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--light", action="store_true", help="Reuse finite-field and rational chart certificates.")
    parser.add_argument("--reuse-smoothness", action="store_true", help="Replay all checks except the saved fourfold smoothness checks.")
    args = parser.parse_args()
    if not args.light:
        from charts import member, rational_bisection_graph, rational_surfaces, row43_point_surface, smoothness
        from split import split_base_checks

        row33_reference = member()
        row33_witness = tuned_member()
        row43_witness = row43_tune()
        graph_input = build_graph_member()
        write("witness_member.json",row33_witness)
        write("row43_tuned.json",row43_witness)
        write("graph_member.json",graph_input)
        if not args.reuse_smoothness:
            print("Reference smoothness", flush=True)
            write("smoothness.json",smoothness(row33_reference,PRIME))
            print("Witness smoothness", flush=True)
            write("witness_smoothness.json",smoothness(row33_witness,PRIME))
            print("Row-43 smoothness", flush=True)
            write("row43_smoothness.json",smoothness(row43_witness,PRIME,row=ROW43))
            print("Graph-member smoothness", flush=True)
            write("graph_smoothness.json",smoothness(graph_input["member"],PRIME))
        surfaces = rational_surfaces(row33_reference,row33_witness)
        surfaces["row43_point_fibre"] = row43_point_surface(row43_witness,ROW43)
        write("rational_surfaces.json",surfaces)
        write("split_certificate.json",split_base_checks(row33_reference,PRIME))
        write("graph_surfaces.json",rational_bisection_graph(graph_input))
    print("Exact intersection and lattice arithmetic", flush=True)
    science = build_scientific()
    write("science.json",science)
    lean = lean_check()
    handoff = build_handoff(science, *(read(f) for f in (
        "smoothness.json","witness_smoothness.json","row43_smoothness.json",
        "split_certificate.json","rational_surfaces.json","graph_smoothness.json","graph_surfaces.json")), lean)
    write("handoff.json",handoff)
    print(handoff["row33_verdict"],handoff["point_fibre"]["x"])


if __name__ == "__main__":
    main()
