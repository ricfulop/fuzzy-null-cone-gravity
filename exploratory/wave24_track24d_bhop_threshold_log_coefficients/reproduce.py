"""Replay the gauge screen. Run through local_job.py under the frozen CPU cap."""
import argparse
from fractions import Fraction as Q
from itertools import product
import json
from math import log, pi
from pathlib import Path

from envelope import projected_envelope_bound, validate_supply_guards
from geometry import gauge_data, geometry_data
from rge import offsets
from thresholds import adjoint_kk_coefficients, certificate, literature_controls, scalar_models, solve, split_indices, supply, vectors
from verdict import gauge_grade, gauge_verdict, m02_verdict, tier_a_verdict

HERE = Path(__file__).resolve().parent


def serial(data):
    return json.loads(json.dumps(data, allow_nan=False, default=str))


def read(name):
    return json.loads((HERE/name).read_text())


def write(name, data):
    (HERE/name).write_text(json.dumps(serial(data), ensure_ascii=False, allow_nan=False, indent=2)+"\n")


def gauge_screen():
    design = read("design_gate.json")
    rg = design["matching"] | {"string_prefactor":design["control"]["M_str_over_g_str_GeV"]}
    gx = design["control"]
    geo, gauge = geometry_data(), gauge_data()
    v = vectors(gauge,rg["vector_multiplet_b_over_T"])
    vp = vectors(gauge,rg["vector_sensitivity_b_over_T"])
    v22 = {key:v[key] for key in ("XY","TrHu","TrHd")}
    ac, da = rg["alpha_s_centre_sigma"]
    mt, dt = rg["mt_centre_sigma_GeV"]
    calc = lambda ms,g,a,m,**options: offsets(ms,g,a,m,rg,**options)

    def point(ms,g,a,m,**options):
        rel = calc(ms,g,a,m,**options)
        t = [2*pi*x for x in rel]
        return {"MS_GeV":ms, "g_str":g, "alpha_s":a, "mt_GeV":m, "options":options,
                "relative":rel, "t":t, "BHOP":solve(v,t), "22B":solve(v22,t,objective="XY")}

    centre = [point(ms,0.7,ac,mt) for ms in (1e10,1e11,1e12)]
    legacy = [point(1e11,g,ac,mt) for g in (0.5,0.6,0.7,0.8,0.9,1.0,1.2)]
    legacy += [point(1e11,0.7,ac+i*da,mt+j*dt) for i,j in ((-1,0),(1,0),(0,-1),(0,1))]
    legacy += [point(1e11,0.7,ac,mt,**kw) for kw in ({"top_boundary":True},{"tan_beta":3})]
    sampled = [point(ms,g,a,m) for ms,g,a,m in product((1e10,1e11,1e12),(0.5,0.7,1.2),
                                                        (ac-da,ac,ac+da),(mt-dt,mt,mt+dt))]
    legacy_min = min(legacy,key=lambda p:p["BHOP"]["objective"])
    sample_min = min(sampled,key=lambda p:p["BHOP"]["objective"])
    box = [tuple(map(Q,col)) for col in rg["X24C_legacy_t_box"]]
    window = Q(rg["X24C_exact_split_guard"])
    y = (-1,Q(2,5))
    cap22 = certificate(y,v22,box,window,{"XY":Q(0)})
    no_split = certificate((-1,-2),v22,box,Q(0),{})
    # Exact arithmetic on a padded rectangular box for the full sampled grid only.
    grid_box = [(Q(-57),Q(-42)),(Q(10),Q(16))]
    assert all(all(l <= t <= u for t,(l,u) in zip(p["t"],grid_box)) for p in sampled)
    grid_uniform = certificate(y,v,grid_box,window,dict.fromkeys(v,Q(241,100)))
    legacy_uniform = certificate(y,v,box,window,dict.fromkeys(v,Q(208,100)))
    validate_supply_guards(gx,rg)
    projected_lower = projected_envelope_bound(rg)
    envelope_uniform_margin = projected_lower - grid_uniform["total_upper"]
    kappa = gx["Kaplunovsky_kappa"]
    caps = {str(g):{str(gs):{str(d):supply(kappa,g,gs,d,3) for d in (1,2,4,6)}
                    for gs in (0.3,1,2)} for g in (0.5,0.7,1.2)}
    models = scalar_models(gauge,geo)
    kk = adjoint_kk_coefficients(gx["limits"])
    limit_rows = {}
    dims = {"E1":2,"E2":2,"P1":2,"E1+E2":4,"E1+P1":4,"E2+P1":4,"E1+E2+P1":6}
    for limit in gx["limits"]:
        coefs = {k:row[limit] for k,row in models.items()}
        limit_rows[limit] = {
            "scalar_c":coefs, "adjoint_KK_Dolbeault_torsion_c":dict.fromkeys(coefs,kk[limit]),
            "full_string_effective_c":dict.fromkeys(coefs),
            "proxy_log_gs1_at_g4_point7":{k:None if c is None else float(c)*caps["0.7"]["1"][str(dims[limit])]
                                         for k,c in coefs.items()},
            "proxy_log_gs2_at_g4_point7":{k:None if c is None else float(c)*caps["0.7"]["2"][str(dims[limit])]
                                         for k,c in coefs.items()},
            "physical_exclusion_certificate":None, "derived_physical_point":None}
    uniform_grid_lp_matches = sum(solve(v,p["t"],objective="feasibility",
                                      caps=dict.fromkeys(v,supply(kappa,p["g_str"],1,2,3))) is not None
                                  for p in sampled)
    growth = {str(g): {str(gs):log(4*pi*gs**2/g**2)/6 for gs in (0.3,1,2)}
              for g in (0.5,0.7,1.2)}
    common = tuple(sum(v[k][i] for k in gauge["classes"]) for i in range(2))
    assert common == v["XY"]
    growth_cert = certificate(y,{"common_adjoint_growth":common,"TrHu":v["TrHu"],"TrHd":v["TrHd"]},
                              grid_box,window,{"common_adjoint_growth":Q(2,3)})
    return (
        {"schoen":geo,"Spin10":gauge},
        {"matched_columns":v,"split_indices":split_indices(),"scalar":limit_rows,"physical_reason":
         "Need the actual adiabatic equivariant spectrum or heat traces, gauge-bundle and spin weighting, IR cluster and string matching.",
         "real_1D":"Separate flat circle sensitivity only",
         "flat_shift_supply":caps,"adjoint_KK_growth_from_V1":growth,
         "adjoint_KK_common_column":common,"heuristic_elliptic_c":Q(7,3),"heuristic_base_c":Q(17,9),
         "literature_controls":literature_controls()},
        {"central":centre, "legacy":legacy, "legacy_min":legacy_min, "sample_grid":sampled,
         "sample_min":sample_min,"sample_count":len(sampled),
         "legacy_22B_exact_lower":cap22["margin"]/cap22["class_projections"]["XY"],
         "legacy_22B_cert":cap22,"legacy_22B_no_split":no_split,"legacy_uniform_cert":legacy_uniform,
         "sample_box":grid_box,"envelope_projected_target_lower":projected_lower,
         "envelope_uniform_margin":envelope_uniform_margin,"adjoint_growth_only_cert":growth_cert,
         "adjoint_growth_only_envelope_margin":projected_lower-growth_cert["total_upper"],"sample_box_uniform_cert":grid_uniform,
         "uniform_grid_lp_matches":uniform_grid_lp_matches,
         "b_minus_2_legacy_gstr_point5":solve(vp,legacy_min["t"])["objective"],
         "kappa":kappa}
    )


def assess(thresholds, d5, evidence):
    limits = thresholds["scalar"].values()
    def certified(row):
        cert = row["physical_exclusion_certificate"]
        return cert is not None and cert["scope"] == "physical" and Q(cert["margin"]) > 0
    def matched(row):
        point = row["derived_physical_point"]
        return (point is not None and not point["fitted"] and point["residual_verified"]
                and 0 < point["gs"] <= 1 and bool(point["moduli"]))
    gauge = gauge_grade(fitted=evidence["fitted_threshold_claim"],
                        derived_match=any(matched(row) for row in limits),
                        all_limits_excluded=bool(limits) and all(certified(row) for row in limits))
    grades = {
        "freeze":"PASS" if evidence["physical_mass_sheet_complete"] else "OPEN",
         "operators":"PASS" if d5 and all(d5["dimension_amplitudes"].get(str(d)) is not None
                                        for d in (4,5,6)) else "OPEN",
        "lifetimes":"PASS" if evidence["both_lifetime_envelopes_above_limits"] else "OPEN",
        "gauge":gauge,
        "higgs":"PASS" if evidence["vacuum_derived_higgs_match"] else "OPEN",
    }
    parity = "PASS" if evidence["exact_matter_parity"] else "FAIL"
    return {"grades":grades,"gauge":gauge_verdict(gauge),"M02":m02_verdict(grades),
            "tier_A_grade":parity,"tier_A":tier_a_verdict(parity)}


def vacuum_evidence(equivariant, thresholds):
    inputs = read("vacuum_inputs.json")
    masses = inputs["masses"]
    # A checked physical point is the only potential source of a fit flag in this track.
    matches = [row["derived_physical_point"] for row in thresholds["scalar"].values()]
    breaking = [equivariant["Spin10"]["spinor"][field]["x"] for field in inputs["visible_charge_breaking"]
                if inputs["observable_massless"][field] and equivariant["Spin10"]["spinor"][field]["x"]]
    return dict(fitted_threshold_claim=any(match and match["fitted"] for match in matches),
                physical_mass_sheet_complete=all(value is not None for value in masses.values()),
                both_lifetime_envelopes_above_limits=all(
                    value is not None and value > limit
                    for value,limit in zip(inputs["lifetime_lower_envelopes"].values(),(2.4e34,5.9e33))),
                vacuum_derived_higgs_match=masses["tan_beta"] is not None and masses.get("verified_higgs_match",False),
                exact_matter_parity=bool(breaking) and all(x % 2 == 0 for x in breaking))


def stage1():
    equivariant, thresholds, results = gauge_screen()
    evidence = vacuum_evidence(equivariant,thresholds)
    results["evidence"] = evidence
    results["verdicts"] = assess(thresholds,None,evidence)
    for name,data in (("equivariant_data.json",equivariant),("thresholds.json",thresholds),("results.json",results)):
        write(name,data)
    print(results["verdicts"], flush=True)


def handoff(equivariant, thresholds, results):
    codes = results["verdicts"]
    screen = results.get("D5")
    if codes["gauge"] == "GAUGE-FAIL (scoped)" and screen is not None:
        raise ValueError("D5 screen must be absent after gauge FAIL")
    context = read("vacuum_inputs.json")["context_24A"]
    minimum = results["sample_min"]
    return serial({
        "track":"24D", "vacuum":"BHOP", "base":read("design_gate.json")["base"],
        "recommendation":{"GAUGE-FAIL (scoped)":"KILL (scoped)","GAUGE-FEASIBLE":"HOLD pending other M02 gates",
                          "UNDECIDED":"HOLD"}[codes["gauge"]],
        "verdicts":codes,
        "gauge": {
            "legacy_fixed_MS_LP_min":results["legacy_min"]["BHOP"]["objective"],
            "joint_sample":{k:minimum[k] for k in ("MS_GeV","g_str","alpha_s","mt_GeV")} |
                           {"LP_min":minimum["BHOP"]["objective"],"points":results["sample_count"]},
            "central_offsets":[{"MS_GeV":p["MS_GeV"],"delta":p["relative"]} for p in results["central"]],
            "legacy_22B_Farkas_lower":results["legacy_22B_exact_lower"],
            "uniform_grid_LP_matches":results["uniform_grid_lp_matches"],
            "uniform_reference_supply_gs1":thresholds["flat_shift_supply"]["0.7"]["1"]["2"],
            "adjoint_relative_volume_log_factor":"1/6",
            "adjoint_KK_coefficients":{k:row["adjoint_KK_Dolbeault_torsion_c"]
                                       for k,row in thresholds["scalar"].items()},
            "adjoint_KK_common_column":thresholds["adjoint_KK_common_column"],
            "adjoint_only_target_projection_deficit_lower":results["adjoint_growth_only_envelope_margin"],
            "envelope_projected_uniform_margin":results["envelope_uniform_margin"],
            "absolute_thresholds_available":all(all(v is not None for v in row["full_string_effective_c"].values())
                                                for row in thresholds["scalar"].values()),
        },
        "equivariance":{
            "broken_dynkin_indices":equivariant["Spin10"]["broken_T"],
            "broken_roots":sum(row["generators"] for row in equivariant["Spin10"]["classes"].values()),
            "characters":{k:row["characters"] for k,row in equivariant["Spin10"]["classes"].items()},
            "cover_nonidentity_fixed_pairs":sum(row["compatible_pairs"] for row in equivariant["schoen"]["fixed"]),
        },
        "D5":None if screen is None else {
            "harmonic_triplets":screen["harmonic_triplets"],
            "left_independent":screen["left_independent"], "right_independent":screen["right_independent"],
            "massive_exchange_status":screen["massive_exchange_status"], "benchmarks":screen["benchmarks"],
        },
        "context_24A":context | {"matching_witness_in_control":None},
        "next":{"computation":"Charge-weighted relative Dolbeault determinants for the four visible bundle sectors at one marked controlled Schoen point",
                "pilot_local_CPU_core_hours":[8,16],"full_threshold_cost":"Unpriced until spectral and string remainder controls exist"},
        "remote_spend_USD":read("design_gate.json")["budget"]["remote_USD"],
        "files":["report.md","design_gate.json","equivariant_data.json","thresholds.json","results.json","Certificates.lean"]
    })


def stage2():
    equivariant, thresholds, results = map(read, ("equivariant_data.json","thresholds.json","results.json"))
    verdict = assess(thresholds,None,results["evidence"])
    if verdict["gauge"] == "GAUGE-FAIL (scoped)":
        raise RuntimeError("Stage 2 is excluded by the Stage 1 stop rule")
    from selection import screen
    design = read("design_gate.json")
    inputs = design["matching"] | {"string_prefactor":design["control"]["M_str_over_g_str_GeV"]}
    results["D5"] = screen(equivariant["Spin10"],read("vacuum_inputs.json"),inputs)
    results["verdicts"] = assess(thresholds,results["D5"],results["evidence"])
    write("results.json",results)
    write("wave24_handoff.json",handoff(equivariant,thresholds,results))
    print(results["verdicts"], flush=True)


def validate_handoff(candidate, equivariant, thresholds, results):
    expected = handoff(equivariant,thresholds,results)
    if json.dumps(expected,sort_keys=True,allow_nan=False) != json.dumps(candidate,sort_keys=True,allow_nan=False):
        raise ValueError("Handoff differs from evidence-derived fields")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    stages = parser.add_mutually_exclusive_group(required=True)
    stages.add_argument("--stage1", action="store_true")
    stages.add_argument("--stage2", action="store_true")
    args = parser.parse_args()
    (stage1 if args.stage1 else stage2)()
