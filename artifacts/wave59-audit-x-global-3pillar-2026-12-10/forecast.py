"""Independent arithmetic audit of the supplied likelihood surrogates."""
from math import exp
from pathlib import Path
import json
from scipy.stats import norm

G3 = Path(__file__).resolve().parents[2] / "exploratory/wave59_global_3pillar_lock_2030_forecast/results/pillar_g3.json"


def forecast():
    target = json.loads(G3.read_text())
    rows = {row["id"]:row for row in target["observatories"]}
    stamp = {key:row["sigma_timeline_2026_2030"][-1] for key,row in rows.items()}
    timeline = lambda key: list(rows[key]["sigma_uncertainty_by_year"].values())
    recalc = {
        "DESI_DR3_Y5":[float(norm.isf(.5*exp(-x["de_delta_chi2_proj"]/2))) for x in timeline("DESI_DR3_Y5")],
        "Euclid":[.126/x["sigma_w0"] for x in timeline("Euclid")],
        "Nancy_Grace_Roman":[.12/x["sigma_wp"] if x["sigma_wp"] else 0. for x in timeline("Nancy_Grace_Roman")],
        "Rubin_LSST":[.126/x["sigma_w0"] for x in timeline("Rubin_LSST")],
        "Simons_Observatory_and_LiteBIRD":[.13854/x["SO_sigma_Neff_goal"] for x in timeline("Simons_Observatory_and_LiteBIRD")],
        "LEGEND1000_and_nEXO":[18.4/x["effective_sigma_mbb_meV"] for x in timeline("LEGEND1000_and_nEXO")],
        "ALPHA_Haloscope":[7.654782986831518e-15/x["sigma_g_ag_GeV_inv"] if x["sigma_g_ag_GeV_inv"] else 0.
                            for x in timeline("ALPHA_Haloscope")],
    }
    floor = .05878431004734465
    comparison = target["competitor_comparison_matrix"]
    return {
        "observatory_rows": len(rows), "comparison_cells": sum(len(row)-1 for row in comparison),
        "target_endpoint":stamp, "scenario_arithmetic":recalc,
        "desi_ordering_separation_if_NO_at_floor_sigma":(.10043-floor)/.02,
        "desi_two_dof_five_sigma_delta_chi2":-2*float(norm.logsf(5)) - 2*.6931471805599453,
        "desi_alternate_cmb_neutrino_width_ratio":(.163-floor)/(.0774-floor),
        "SO_Neff_baseline":.13854/.07,
        "LiteBIRD_conditional_post2030":.003567/.001,
        "EOY_2026_Roman":0.,
        "r_singlet_vs_two_field_absolute_difference":.003567-.0035152605372504556,
        "precise_joint_likelihoods_established":False,
    }


if __name__ == "__main__":
    print(json.dumps(forecast(),indent=2,sort_keys=True))
