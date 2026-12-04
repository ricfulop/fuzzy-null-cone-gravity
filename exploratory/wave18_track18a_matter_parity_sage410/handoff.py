"""Canonical, exact Wave 19 handoff with provenance-bound evidence files."""
import hashlib
import json
from pathlib import Path

from base import HERE
from explain_equal import equality
from geometry import dump

EVIDENCE = (
    "base_screen.json","structural_default.json","structural_twists.json","decisions.tsv",
    "geometry_410_4_6_graph1.json","geometry_410_4_6_graph5.json",
    "geometry_410_2_3_graph1.json","geometry_356_1_0_graph4.json",
    "charts_410_4_6_graph1.json","charts_410_4_6_graph5.json",
    "charts_410_2_3_graph1.json","charts_356_1_0_graph4.json",
    "hodge_cohomology.json","intersection_410_4_6.json","intersection_410_2_3.json",
    "intersection_410_6_4.json","intersection_356_1_0.json","intersection_420_0_4.json",
    "base_incidence_410_4_6_1.json","base_incidence_410_4_6_5.json",
    "base_incidence_410_2_3_1.json","bisections_410_4_6_1.json",
    "bisections_410_4_6_5.json","bisections_410_2_3_1.json",
    "multiplicity_410_4_6_1.json","multiplicity_410_4_6_5.json",
    "witness.json","probes.json","lean_result.json","inputs/provenance.tsv",
    "evidence/rejected_410_6_4_geometry.json","evidence/rejected_410_6_4_charts.json",
)


def read(name):
    return json.loads((HERE/name).read_text())


def counts(slug):
    return [{k:doc[k] for k in ("prime","passed")} | {"total":len(doc["charts"])}
            for doc in read(f"charts_{slug}.json")]


def hodge(chi):
    h=read("hodge_cohomology.json")
    assert h["O"]==[[0,0,0,0,0,1],[1,0,0,0,0,0]]
    for k,(left,right) in h.items():
        if k!="O":
            assert not any(left[1:]+right[1:])
    h11=len(h)-2-5
    h21=0
    h31=chi//6-8-h11
    return [h11,h21,h31,44+4*h11+4*h31]


def build():
    base=read("base_screen.json")
    inv=read("intersection_410_4_6.json")
    w=read("witness.json")
    p=read("probes.json")
    eq=equality()
    qs=p["410_4_6"]["weights"]
    charge={n:int(x["three_times_Z2_charge"])%2 for n,x in qs.items()}
    return {
        "verdict":"OBSTRUCTED",
        "recommendation":"KILL for the fixed three-family divisor-product flux",
        "scope":"Sage 410 T2, Y31 phase, W2=D4, W3=D6, S7=S9=Kbar",
        "base_sha":"35f67a9beda43ede9f3e26620517ffbb4a975e1b",
        "brief_sha256":"bbeb99dcfb4e602eb7738abe1b6e3019b5a998b635441c16107b48f8792a3945",
        "base":{k:base[k] for k in ("h11","Kbar3","c1c2","J_star","mori","tau_star")},
        "equal_volume":eq,
        "geometry":{k:inv[k] for k in ("chi","chi_over_24","c2_squared","rank_L","smith_L","abs_disc_L")}
        | {"Hodge_h11_h21_h31_h22":hodge(inv["chi"]),
           "D5_graph_chart_checks":counts("410_4_6_graph5"),"D1_graph_chart_checks":counts("410_4_6_graph1")},
        "flux":{k:inv[k] for k in ("chiralities","vertical_target_kernel","target_rank",
                                  "transversal_massless_rank","G_squared","formal_N_D3","x_squared",
                                  "order_x_mod_L","x_nonintegral_toric_pairings","x_matter_pairings")}
        | {"F_theory_limit_primitive":True,"resolved_interior_primitive":False},
        "integral_witnesses":{"graphs":w["graphs"],"forced_split_singlets":p["410_4_6"]["split_singlets"]},
        "family":{k:v for k,v in w["family"].items() if k!="HNF_coordinates_at_bound"},
        "one_direction_remainders":w["one_direction_remainders"],
        "discrete_charges_mod2":charge,
        "scope_spectrum":"physical curve cohomology not triggered",
        "fallbacks":{
            "410_D2_D3":{"verdict":"OBSTRUCTED","tau_eq":"5",
                         "formal_N_D3":p["410_2_3"]["formal_N_D3"],
                         "witness":p["410_2_3"]["graph_witness"]["x_pairing"],
                         "charts":counts("410_2_3_graph1")},
            "356_D1_D0":{"verdict":"tuned member fails smoothness, formal flux screen only",
                         "formal_N_D3":p["356_1_0"]["formal_N_D3"],
                         "candidate_witness":p["356_1_0"]["graph_witness"]["x_pairing"],
                         "charts":counts("356_1_0_graph4")},
            "420_D0_D4":{"verdict":"universal singular stratum in fixed phase",
                         "forced_singular":p["420_0_4"]["structural_singular"]},
            "retwist_probes":{k:p[k] for k in ("K_plus_D4","K_minus_D2")},
            "certified_three_family_survivors":0},
        "wave19":"Spectrum prerequisite — marked integral (2,2) lift with vertical projection x and a primitive orthogonal remainder within the D3 budget",
        "remote_spend_USD":0,
        "sha256":{name:hashlib.sha256((HERE/name).read_bytes()).hexdigest() for name in EVIDENCE},
    }


def verify(candidate, expected=None):
    canonical=lambda value:json.dumps(value,sort_keys=True,separators=(",",":"),allow_nan=False)
    assert canonical(candidate)==canonical(build() if expected is None else expected), "handoff differs from certified evidence and exact regeneration"


if __name__=="__main__":
    dump("handoff.json",build())
