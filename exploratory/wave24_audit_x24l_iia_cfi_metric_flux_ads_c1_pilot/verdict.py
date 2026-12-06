"""Turn independent measurements into the frozen audit grades and recommendation."""
from collections import Counter
from fractions import Fraction
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
GATE=json.loads((ROOT/"design_gate.json").read_text())

SCOPE=("CFI §6.2 isotropic supersymmetric so(4) family at leading order, with a "
       "homogeneous unwarped internal metric and smeared sources, on the simply "
       "connected cover with the factor-swap orientifold, and with or without "
       "the specified diagonal Z2×Z2 rotations")
NEXT=("Rebuild one quantized weak-coupling Iwasawa point, its projected D6 cycles, "
      "tadpoles and full retained physical closed-sector mass matrix")
NEXT_GATE=("Record one integral orientifold-compatible pair with nonzero chiral "
           "index, calibrated closure, off-shell gauge invariance and a species-"
           "resolved tadpole solution. Require weak coupling and a controlled "
           "bulk spectrum, with any physical flat direction or nonpositive "
           "Hessian entry explicit. Stop at 1 core-hour or at a decisive failed "
           "condition. An incomplete spectral bound or spectrum remains OPEN.")


def grades(m):
    g=m["geometry"]
    s=m["supersymmetry"]
    numerics=m["controls"]
    kk_ratio=Fraction(g["spin2_R_ratio"])
    return {
        "axion":"CONFIRMED" if s["kernel"]==[1,-4,-4,-4] and g["literal_shift_rank"]==2 else "REFUTED",
        "kk":"CONFIRMED-SCOPED" if (kk_ratio==Fraction(3,10) and
                                   s["spin2_continuous_supremum"]<GATE["kk_threshold"]) else "OPEN",
        "d6":"CONFIRMED" if all(not g["table2"][name]["closed"] and any(g["table2"][name]["off_shell"])
                               for name in ("a","h1","h2")) else "REFUTED",
        "orbit_chirality":"CONFIRMED" if g["cover_orbit_max_intersection"]==1 else "REFUTED",
        "physical_repair":"AMENDED" if g["M1_calibrated_charge"]==[-8,-2,-2,-2] else "OPEN",
        "quantized_supremum":"AMENDED" if numerics["discrete_kk_maximum"]<4 else "OPEN",
        "alternative_pilot":"CONSTRUCT" if g["iwasawa"]["complementary_calibrated_planes"] else "CATALOG",
    }


def verdict(g):
    checked={
        "AXION-UNLIFTED":g["axion"]=="CONFIRMED",
        "CONTROL-FAIL":g["kk"] in {"CONFIRMED-SCOPED","CONFIRMED-GENERAL"},
        "CONSISTENCY-FAIL":g["d6"]=="CONFIRMED",
    }
    active=[name for name in GATE["grade_order"] if checked[name]]
    if not active:
        if all(g[k]=="PASS" for k in ("axion","kk","d6")):
            active=["C1-CANDIDATE"]
        else:
            active=["INCOMPLETE"]
    amended=any(g[k]=="AMENDED" for k in ("physical_repair","quantized_supremum"))
    return {"primary":active[0],"triggered":active,
            "track_verdict":"AMENDED" if amended or not all(checked.values()) else "CONFIRMED",
            "kill_recommendation":"RECOMMEND-SCOPED-KILL" if checked["CONTROL-FAIL"] else "DO-NOT-KILL"}


def handoff(m, findings):
    g=grades(m)
    vv=verdict(g)
    next_step = NEXT if g["alternative_pilot"]=="CONSTRUCT" else "Stage-1/2 P² point-wall catalog pilot"
    next_gate = NEXT_GATE if g["alternative_pilot"]=="CONSTRUCT" else (
        "Require a point wall and a compatible class-rank stencil for an explicit phase."
    )
    decisive = ("KK spin-2 upper bound below 100 on the named background"
                if vv["kill_recommendation"]=="RECOMMEND-SCOPED-KILL" else "OPEN")
    info=m["geometry"]
    return {"audit":"X24L","grades":g,"verdict":vv,"scope":SCOPE,
            "decisive_failure":decisive,
            "severity_tally":dict(Counter(row[1] for row in findings)),
            "witness":{"kernel":m["supersymmetry"]["kernel"],"spin2_R_ratio":info["spin2_R_ratio"],
                       "spin2_h8":m["controls"]["rows_gs_curv_spin2"]["8"][2],
                       "spin2_continuous_supremum":m["supersymmetry"]["spin2_continuous_supremum"],
                       "spin2_even_coefficient_maximum":m["controls"]["discrete_kk_maximum"],
                       "binary_icosahedral_factor":info["binary_icosahedral_h8_to_cover_factor"],
                       "closed_orbit_intersection_bound":info["cover_orbit_max_intersection"]},
            "next":{"computation":next_step,"pilot_gate":next_gate,"cap_local_core_hours":1,
                    "accounting":"positive construction with a named witness target"},
            "credit":{"core_link_3":"C1 scoped negative","c1_pass":False,"gate_ii":"recommendation pending user",
                      "c4_strict":"unassessed","c4_m02":"unassessed"},
            "remote_usd":0}
