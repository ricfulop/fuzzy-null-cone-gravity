"""Derive the dossier, compact cross-track handoff and efficiency figure."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
import numpy as np

from common import HERE, checked, save

CONTEXT = ("In Wave 15, dropping the compressed Planck block reduced the non-phantom versus "
           "unrestricted CPL Δχ² from 10.69 to 1.64 (DES-SN5YR) and from 5.61 to 0.07 (Pantheon+).")


def read(name):
    return json.loads((HERE / name).read_text())


def scenario_range(case):
    return sorted([r["z_one_sided"] for r in case["simulation"]["null_scenarios"].values()])


def exports():
    cosmos, echo, validation = [read(n) for n in ["cosmology_results.json","echo_results.json","validation_results.json"]]
    primary = {g["sn"]:g for g in cosmos["grid"] if g["cmb"]=="TTTEEE+low" and not g["rsd"] and g["prior"]=="wave15"}
    with_place = next(r for r in np.loadtxt(checked("desi_dr2_bao_mean"),dtype=str) if float(r[0])==.934 and r[2]=="DM_over_rs")
    lists = np.loadtxt(checked("desi_dr2_bao_mean"),dtype=str).tolist()
    i = lists.index(with_place.tolist())
    now = float(with_place[1])
    sigma = float(np.sqrt(np.loadtxt(checked("desi_dr2_bao_cov"))[i,i]))
    forecast = {
        "Euclid_DR1": {
            "kind":"Model-point prediction at the Wave 15 redshift grid. No survey error, forecast significance or independent measurement is used.",
            "official_release_scope":"DR1-Foundation contains catalogs. The cosmology data products are planned for June 2027 per the release paper.",
            "source":"https://pubs.euclid-ec.org/public/dr1/aussel.pdf",
            "theory_points":{
                sn:{model:fit["derived"]["distance_forecast"] for model,fit in members.items()}
                for sn,members in cosmos["base"].items()},
        },
        "DESI_DR3_scenario": {
            "kind":"Illustrative five-year exposure scaling from DR2's three years; assumes fixed effective information rate, same redshift bin, no systematic floor.",
            "observable":"D_M(0.934)/r_d",
            "DR2_value":now,"DR2_sigma":sigma,"conditional_DR3_sigma":sigma*np.sqrt(3/5),
            "independence":"DR3 and DR2 overlap and this scenario gives no combined likelihood or detection significance.",
            "source":"https://doi.org/10.1103/tr6y-kpc6",
        },
    }
    dossier = []
    for sn,case in primary.items():
        p = case["CPL"]["theta"]
        wa, w0 = p[8],p[7]
        scale_at_cross = 1+(w0+1)/wa
        z_cross = 1/scale_at_cross-1 if 0 < scale_at_cross < 1 else None
        dossier.append({
            "id":"wz-"+sn,"label":"phenomenological",
            "observable":"Profile Δχ² between non-phantom CPL and unrestricted CPL with lensed Planck spectra",
            "current":{"sample":sn,"value":case["q"],"best_fit_crossing_z":z_cross,
                       "uncertainty":{"numerical_accuracy_shift":validation[sn]["difference"],
                                      "one_sided_z_range_across_two_tangent_nulls":scenario_range(case),
                                      "monte_carlo_p_intervals":{k:v["p_binomial_95"] for k,v in case["simulation"]["null_scenarios"].items()}}},
            "threshold":{"global_p_max":.00134989803163,
                         "conditions":"A fully calibrated composite-null test on a frozen likelihood, reproduced with independent late-time data and independent handling of CMB systematics."},
            "falsifies_model":"Non-phantom CPL within the tested flat PPF background and perturbation assumptions",
            "status":"open","historical_cmb_sensitivity":CONTEXT,
            "forecast":{"Euclid_DR1":{
                "kind":forecast["Euclid_DR1"]["kind"],
                "source":forecast["Euclid_DR1"]["source"],
                "CPL":forecast["Euclid_DR1"]["theory_points"][sn]["CPL"],
                "nonphantom":forecast["Euclid_DR1"]["theory_points"][sn]["nonphantom"],
            }},
        })
    dossier.append({
        "id":"bao-z0934","label":"phenomenological","observable":"D_M(0.934)/r_d",
        "current":{"value":now,"uncertainty":{"one_sigma":sigma,"release":"DESI DR2"}},
        "threshold":{"absolute_standardized_residual_min":3.,
                     "conditions":"Pre-register the redshift bin, use a held-out measurement and propagate observational and predicted uncertainty including their covariance."},
        "falsifies_model":"The frozen baseline ΛCDM distance prediction conditional on its calibrated parameters",
        "status":"open","forecast":forecast["DESI_DR3_scenario"],
    })
    for name,v in echo["events"].items():
        e = next(x for x in v["efficiencies"] if x["rho_injected"]==8.)
        dossier.append({
            "id":"echo-"+name,"label":"phenomenological",
            "observable":"Maximum H1/L1 phase-incoherent echo-bank matched-filter power",
            "current":{"value":v["on_stat"],"uncertainty":{
                "quantity":"nominal slide rank sensitivity to deletion of one-second anchor blocks",
                "range":v["slide_p_leave_1sec_block_range"],
                "interpretation":"dependent-window diagnostic"},"nominal_slide_rank":v["slide_rank"]["p_rank"],
                "local_injection_efficiency_snr_8":e["on_fraction"]},
            "threshold":{"familywise_p_max":.0027,
                         "conditions":"Use independent days of off-source controls, validate near-merger exchangeability and detector coherence, then replicate on a held-out event."},
            "falsifies_model":"No-echo template-null model for the declared bank and calibrated detector background",
            "status":"inconclusive",
        })
    save("falsifier_dossier_v1.json",dossier)
    save("conditional_forecasts.json",forecast)
    handoff = {"context":CONTEXT,"model_delta_chi2":{},"primary":{},"robustness":[],
               "echoes":{},"scope":"Phenomenological only. Gate 5 observational evidence."}
    for sn,case in primary.items():
        baselines = cosmos["base"][sn]
        chi0 = baselines["LambdaCDM"]["chi2"]
        handoff["model_delta_chi2"][sn] = {model:rec["chi2"]-chi0 for model,rec in baselines.items()}
        handoff["primary"][sn] = {"q":case["q"],"tangent_z_range":scenario_range(case),
                                  "q_high_accuracy":validation[sn]["accuracy_1_4_Q"]}
    for case in cosmos["grid"]:
        row = {k:case[k] for k in ["sn","cmb","rsd","prior","q"]}
        row["z_range"] = scenario_range(case)
        row["rhat_max"] = case["diagnostics_local_iid"]["rank_folded_split_rhat_max"]
        row["bulk_ess_min"] = min(case["diagnostics_local_iid"]["bulk_ess"])
        handoff["robustness"].append(row)
    for name,event in echo["events"].items():
        handoff["echoes"][name] = {k:event[k] for k in ["on_stat","on_stat_ungated","slide_rank",
          "coincident_rank","slide_p_leave_1sec_block_range","injections","efficiencies"]}
    save("handoff.json", handoff)
    plot(echo["events"])


def plot(events):
    folder = HERE/"figures"
    folder.mkdir(exist_ok=True)
    for basename in ("Arial.ttf","Arial Bold.ttf"):
        path = Path("/System/Library/Fonts/Supplemental")/basename
        font_manager.fontManager.addfont(path)
    plt.rcParams.update({"font.family":"Arial","pdf.fonttype":42,"font.size":9,
                         "axes.spines.top":False,"axes.spines.right":False,"axes.unicode_minus":False,
                         "xtick.direction":"out","ytick.direction":"out","axes.grid":False})
    figure,axes = plt.subplots(1,2,sharey=True,figsize=(6.4,2.8),layout="constrained")
    for ax,(name,event) in zip(axes,events.items(),strict=True):
        eff = event["efficiencies"]
        x = np.array([r["rho_injected"] for r in eff])
        y = np.array([r["on_fraction"] for r in eff])
        lo,hi = np.array([r["binomial_phase_draw_95"] for r in eff]).T
        ax.errorbar(x,y,yerr=[np.maximum(0,y-lo),np.maximum(0,hi-y)],label="Merger neighborhood",
                    color="#19558c",marker="o",capsize=2,linewidth=1.3)
        ax.plot(x,[r["off_fraction"] for r in eff],label="Off-source control",
                color="#a24513",linestyle="--",marker="s",markersize=4,linewidth=1.2)
        ax.set_xticks(x)
        ax.set_yticks([0,.25,.5,.75,1.])
        ax.set_xlabel("Injected network SNR")
        ax.set_ylim(-.025,1.06)
        ax.text(.31,.27,name.replace("_153544",""),transform=ax.transAxes,fontweight="bold",ha="left")
    axes[0].set_ylabel("Recovered fraction")
    axes[1].legend(loc="lower right",frameon=False,fontsize=7)
    for ext in ("png","pdf"):
        figure.savefig(folder/f"echo_recovery.{ext}",dpi=300)
    plt.close(figure)


if __name__ == "__main__":
    exports()
