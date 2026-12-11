"""Produce the fit, coupled perturbation, and counterfactual evidence."""
import csv
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

from background import Background, CONCEPTS
from likelihood import Likelihood, data, fit_panel
from perturbations import A_GRID, K_GRID, doom_control, doom_einstein_fluid, integrate, late_growth
from verdict import SCOPES, SAMPLES

ROOT = Path(__file__).resolve().parent
RSD_Z = np.linspace(.02, 1.5, 75)
ISW_Z = np.linspace(0., 2., 81)


def load(path):
    return json.loads(path.read_text())


def write_json(path, obj):
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False)+"\n")


def input_custody():
    inputs = ROOT/"inputs"
    pins = load(inputs/"sha256.json")
    files = {p.relative_to(inputs).as_posix():p for p in inputs.rglob("*")
             if p.is_file() and p.name != "sha256.json"}
    if set(files) != set(pins):
        raise ValueError("input set mismatch")
    for name,path in files.items():
        if sha256(path.read_bytes()).hexdigest() != pins[name]:
            raise ValueError("input hash mismatch for "+name)
    for name, item in load(inputs/"provenance.json")["inputs"].items():
        if pins[name] != item["sha256"]:
            raise ValueError("Wave 58 archive pin mismatch for "+name)
    return True


def compare_growth(key, first, second):
    denom = np.max(abs(second[key]), axis=-1)
    return float(np.max(np.max(abs(first[key]-second[key]), axis=-1)/np.maximum(denom, 1e-12)))


def diagnose(panel):
    physical, diagnostics, growth_curves, isw_curves = {}, {}, {}, {}
    n = np.log(A_GRID)
    rsd_z = data()[4]
    mode_index = int(np.flatnonzero(K_GRID == .1)[0])
    for sample in SAMPLES:
        physical[sample], diagnostics[sample] = {}, {}
        growth_curves[sample], isw_curves[sample] = {}, {}
        joint = panel[sample]["joint"]
        for model,row in joint.items():
            p = row["parameters"]
            bg = Background(model,p,precise=True)
            v,f = late_growth(bg,RSD_Z)
            growth_curves[sample][model] = dict(velocity=(p["sigma8"]*v).tolist(),
                                               density=(p["sigma8"]*f).tolist())
            if model == "CPL":
                continue
            coupled = integrate(bg)
            full_isw = CubicSpline(n,coupled["isw"],axis=1)(-np.log1p(ISW_Z))
            isw_curves[sample][model] = full_isw
            full_rsd = (p["sigma8"]*CubicSpline(n,coupled["velocity_growth"][mode_index])(
                        -np.log1p(rsd_z))/coupled["d_m"][mode_index,-1])
            vt,_ = late_growth(bg,rsd_z)
            diagnostics[sample][model] = {
                "rsd_at_data": (p["sigma8"]*vt).tolist(), "rsd_coupled_k_0p1":full_rsd.tolist(),
                "rsd_proxy_max_absolute_error":float(max(abs(full_rsd-p["sigma8"]*vt))),
                "constraint":coupled["constraint"],
                "max_abs_Phi":float(np.max(abs(coupled["Phi"]))),
                "isw_z0_by_k":full_isw[:,0].tolist()}
            if model == "LCDM":
                reference = coupled
                continue
            precise = integrate(bg, refine=True)
            check_keys = ("delta_c","theta_c","delta_de","Phi","Psi","d_m","isw")
            refinement = max(compare_growth(k,coupled,precise) for k in check_keys)
            growth_ratio = float(np.max(np.abs(coupled["d_m"][:,-1]/reference["d_m"][:,-1])))
            horizon = bg.horizon()
            physical[sample][model] = {
                "beta":p["beta"], "gamma":1,"ppn_beta":1,"gdot":0,"baryon_coupling":0,
                "conformal_coupling":0, "w_vacuum":-1, "cs2_min":0,
                "vacuum_momentum":float(np.max(abs(coupled["theta_de"]))),
                "vacuum_pressure_rest":float(np.max(abs(coupled["rest_delta_v"]))),
                "gsl_min":horizon["gsl_min"], "density_min":horizon["density_min"],
                "crossings":horizon["crossings"], "z_gsl_max":horizon["z_gsl_max"],
                "constraint":max(coupled["constraint"],precise["constraint"]),
                "refinement":refinement, "growth_ratio":growth_ratio,
                "k_min":float(K_GRID[0]), "k_max":float(K_GRID[-1]), "modes":len(K_GRID),
                "a_min":float(A_GRID[0]), "a_max":float(A_GRID[-1])}
            diagnostics[sample][model]["horizon"] = horizon
            diagnostics[sample][model]["isw_z0_ratio_vs_lcdm_by_k"] = (
                full_isw[:,0]/isw_curves[sample]["LCDM"][:,0]).tolist()
    return physical, diagnostics, growth_curves, isw_curves


def counterfactuals(panel, doom):
    s = "DESY5"
    joint = panel[s]["joint"]
    p0 = joint["LCDM"]["parameters"]
    control = Background("LCDM",p0)
    a = A_GRID
    k = K_GRID[3:4]
    reference = integrate(control,k)
    nested = {}
    for model in CONCEPTS:
        b = Background(model, dict(p0,beta=0))
        nested[model] = {"expansion_max_abs_difference":float(max(abs(b.h2(1/a-1)-control.h2(1/a-1)))),
                         "potential_max_abs_difference":float(np.max(abs(integrate(b,k)["Phi"]-reference["Phi"])))}
    cold = {}
    refits = {}
    for model in CONCEPTS:
        b = Background(model,joint[model]["parameters"])
        q = b.at(np.geomspace(1/1101,1,1200))[5]
        cold[model] = float(min((1+q)*(1+q/.30)))
    reduced = Likelihood(s, "joint", rsd_mask=(True,True,True,True,False,False,False,True))
    for model,row in joint.items():
        fit,_ = reduced.fit(model,row["parameters"])
        refits[model] = {"chi2":fit["chi2"],"converged":fit["converged"],
                         "rsd_chi2":fit["components"]["rsd"]}
    b = Background("C-III",joint["C-III"]["parameters"])
    a0 = integrate(b,k)
    a1 = integrate(b,k,refine=True,a_initial=5e-8)
    return {
        "F0_beta_zero": nested,
        "F1_flip_early_fluid_sign": {"log_gain":doom["stable_sign_log_gain"],
                                      "unstable_log_gain":doom["log_gain"]},
        "F2_cold_interior": {"temperature_ratio":.30,"gsl_min":cold},
        "F3_remove_three_eboss_points": refits,
        "F4_earlier_perturbation_start": {"relative_potential_change":compare_growth("Phi",a0,a1),
                                          "relative_isw_change":compare_growth("isw",a0,a1)},
    }


def write_series(target, growth, isw):
    with (target/"growth.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["sample","model","z","f_velocity_sigma8","f_density_sigma8"])
        for s,models in growth.items():
            for m,curves in models.items():
                w.writerows((s,m,*r) for r in zip(RSD_Z,curves["velocity"],curves["density"],strict=True))
    with (target/"isw.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["sample","model","k_h_Mpc","z","d_weyl_d_eta_per_Mpc"])
        for s,models in isw.items():
            for m,curves in models.items():
                for k,row in zip(K_GRID,curves,strict=True):
                    w.writerows((s,m,k,z,val) for z,val in zip(ISW_Z,row,strict=True))


def execute(target, lean, live, figures):
    verified = input_custody()
    panel, detail = fit_panel()
    physics, diagnostics, growth, isw = diagnose(panel)
    asymptote = doom_control()
    coupled_doom = doom_einstein_fluid()
    if coupled_doom["constraint"] > 1e-6 or coupled_doom["metric_amplitude_log_gain"] < 20.:
        raise ValueError("wrong-sign fluid failed metric verification")
    doom = dict(asymptote, measured_exponent=coupled_doom["exponent"], log_gain=coupled_doom["log_gain"])
    checks = counterfactuals(panel,doom)
    checks["F1_flip_early_fluid_sign"].update(asymptotic=asymptote, finite_k=coupled_doom)
    write_series(target,growth,isw)
    write_json(target/"likelihood.json",{"panel":panel,"details":detail})
    write_json(target/"perturbations.json",diagnostics)
    write_json(target/"counterfactuals.json",checks)
    evidence = {"schema":1,"panel":panel,"physics":physics,"doom":doom,
                "scope":dict.fromkeys(SCOPES,False),
                "integrity":{"lean_theorems":lean["theorems"],"lean_mutations":lean["mutations_killed"],
                             "live_pins":live["verified"],"input_hashes":verified,
                             "counterfactuals":len(checks),"figures":figures}}
    write_json(target/"evidence.json",evidence)
    return evidence
