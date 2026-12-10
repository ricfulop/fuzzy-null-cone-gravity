"""Construct physical RGE and Wilson substitutions for the frozen R5 child process."""
from copy import deepcopy
from hashlib import sha256
from math import log, pi, sqrt
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from coupled_flow import model_for, singlet_match, sm_start, solve_segment
from decay_audit import evaluate as decay
from eft_running import evaluate as eft, score
from kinetic_audit import evaluate as run_kinetics
from mv_betas import LOOP, raw_betas
from probe_a import AMD, HERE, PIN, RESULTS, TARGET, extract, read, write
from repair_sets import flavour, washout
from tamper import digest, reducer
from verdict import GATE, PHYSICAL_NONCLOSURE

F2 = "RIS_crossed_CP_normalized"


def update_coverage(rge,dense):
    manifest = rge["two_loop_coverage_manifest"]
    errs = []
    for name,data in dense.items():
        rec = manifest["oracle_phase_vectors"][name]
        res = []
        for loop,d in data.items():
            vector = [d["vector"][k] for k in rec["active_coupling_names"]]
            rec[f"engine_beta_{loop}loop"] = vector
            err = max(abs(a-b) for a,b in zip(vector,rec[f"oracle_beta_{loop}loop"],strict=True))
            closure = max(d["out_of_basis_yukawa"],d["out_of_basis_scalar"])
            rec[f"closure_s{loop}"] = closure
            res.extend([err,closure])
        rec["reported_max_err"] = max(res)
        errs.append(max(res))
    manifest["oracle_max_err"] = max(errs)
    rge["two_loop_coverage_sha256"] = digest(manifest)[0]


def update_matching(rge, card, spark, central):
    mt,_,initial = sm_start((0,0,0),0)
    mz, ms = 91.1876, card["M_S"]
    sm = model_for((False,)*6)
    low = solve_segment(sm,initial,log(mt),log(mz),3e-11)
    lh = sm.names.index("lH")
    samples = low.sol(np.linspace(log(mt),log(mz),32))
    g1,g2,g3 = (float(g) for g in samples[:3,-1])
    rge["backward_sm_mz_extension"].update(
        scale_min_GeV=mz,scale_max_GeV=mt,knots=32,g1_at_MZ=g1,g2_at_MZ=g2,g3_at_MZ=g3,
        lambda_H_at_MZ=float(samples[lh,-1]),lambda_H_at_mt=initial["lH"],
        min_lambda_H_MZ_to_mt=float(samples[lh].min()),
    )
    sm_ms = solve_segment(sm,initial,log(mt),log(ms),8e-10).y[lh,-1]
    portal, ls, vacuum, shift, mass_shift = singlet_match(sm_ms,card)
    cubic = ls*6*vacuum+card["mu_3"]
    hhm = portal*vacuum+card["mu_HS"]
    tree = hhm**2/(2*ms**2)
    # The equal-mass bubble's finite part at external p²=m² is
    # -∫_0^1 dx log(1-x(1-x)) = 2-π/√3. The degenerate Higgs loop
    # counts four real components. The tadpole derivative is cubic/2.
    rge["finite_threshold_matching"].update(
        v_true_GeV=vacuum,m0_sq_GeV2=ls*vacuum**2+card["mu_3"]*vacuum/2,
        kappa_H_GeV=hhm,kappa_3_GeV=cubic,delta_lambda_H_tree=tree,
        delta_lambda_H_1loop=float(shift-tree),delta_mH2_1loop=mass_shift,
        delta_mS2_1loop=-(3*ls*ms**2+cubic**2*(2-pi/sqrt(3))/2+4*hhm**2)/LOOP,
        delta_tS_1loop=cubic*ms**2/(2*LOOP),
    )
    pq = coupled_thresholds(spark,card,central)["PQ_radial"]
    endpoint = max(spark["central_trajectory"],key=lambda row:row["ln_mu"])
    model = model_for((True,)*6)
    vec = np.array([{"yPQ":pq["yPQ"],"d12":pq["d12"]}.get(k,0) for k in model.names])
    raw = raw_betas(model,vec[:3],*model.embed(vec),dense=True)
    betas = [model.project(*block)[model.names.index("lHPQ")] for block in raw]
    rge["generated_portal"].update(
        y_PQ=pq["yPQ"],y_D1=pq["d12"],beta_lambda_HPQ_fermion_det=float(betas[0]/LOOP),
        expected_minus_12_ypq2_yd12_over_16pi2=-12*pq["yPQ"]**2*pq["d12"]**2/LOOP,
        two_loop_pure_yukawa_shift=float(betas[1]/LOOP**2),lambda_HPQ_at_M_P=endpoint["lHPQ"],
        lambda_SPQ_at_M_P=endpoint["lSPQ"],scope="Independent dense tensor contraction at the PQ threshold",
    )


def update_rge(ev,gate,spark,dense,lane):
    rge = ev["rge"]
    update_coverage(rge,dense)
    grids = deepcopy(spark["grids"])
    central = next(r for r in grids["3"] if r["offsets"]==[0,0,0])
    update_matching(rge,ev["parameters"],spark,central)
    rge.update({k:central[k] for k in ("M_D","M_Q","M_U","alpha_U")})
    rge.update(grids=grids,central_point=central)
    rge["controls"]["degenerate_rQD1_cube"] = deepcopy(spark["degenerate"])
    ceiling = min(rge["Lambda_sp_W48"],rge["Lambda_sp_Cinf"])
    floor = gate["MU_floor_GeV"]
    crossings = [r["M_U"] for r in spark["degenerate"]]
    dc = next(r["M_U"] for r in spark["degenerate"] if r["offsets"]==[0,0,0])
    pass_count = sum(floor < m < ceiling for m in crossings)
    ds = rge["controls"]["degenerate_rQD1_summary"]
    ds.update(central_M_U_GeV=dc,min_M_U_GeV=min(crossings),max_M_U_GeV=max(crossings),pass_count=pass_count)
    rge["degenerate_rQD1_central_M_U_GeV"] = dc
    rge["degenerate_rQD1_summary"].update(central_M_U_GeV=dc,M_U_min_GeV=min(crossings),M_U_max_GeV=max(crossings),
                                          passed_fixed_proton_floor=pass_count,
                                          failed_fixed_proton_floor=len(crossings)-pass_count,
                                          central_M_U_ratio_vs_rQD12=dc/rge["M_U"])
    shards = spark["shards"]
    meta = {
        "parameter_sha256":ev["parameter_sha256"],"host":"spark-0808","paid_usd":sum(r["paid_usd"] for r in shards),
        "workers":max(r["workers"] for r in shards),"MemAvailable_KiB":min(r["mem_available_KiB"] for r in shards),
        "peak_sampled_tree_RSS_KiB":max(r["peak_tree_RSS_upper_KiB"] for r in shards),
        "gzip_archive_bytes":max(r["snapshot_gzip_bytes"] for r in shards),"shards":shards,
        "total_knots_evaluated":sum(r["knots_evaluated"] for r in grids["3"]+spark["degenerate"]),
        "files":{},
    }
    box = {"parameter_sha256":ev["parameter_sha256"],**grids}
    for path,data in (("spark_boxes.json",box),("spark_controls.json",rge["controls"])):
        checksum,nbytes = digest(data,compact=False)
        meta["files"][path] = {"sha256":checksum,"bytes":nbytes,"chunks":1}
        write(lane/"results"/path,data)
    ev["spark_manifest"] = meta
    write(lane/"results/spark_ledger.json",meta)
    measured = decay(ev,gate)
    flavour(ev,measured)
    state = rge["decay"]
    q = measured["rotations"]["up_mass_aligned"]
    ratios = q["ratio_channels"]
    state.update(fixed_M_D_GeV=central["M_D"],fixed_M_Q_GeV=central["M_Q"],
                 n_stable_Q=q["n_stable_Q"],n_stable_D=measured["n_stable_D"],
                 q_yukawa_rank=sum(v>0 for v in q["q_sv"]),
                 d_yukawa_rank=sum(v>0 for v in measured["d_sv"]),
                 tau_max_3sigma_box_s=measured["max_tau_3sigma_s_at_archived_masses"],
                 fcnc_channels={"X_db_over_bound":ratios["Bd"],"X_ds_over_bound":ratios["K0"],
                                "X_sb_over_bound":ratios["Bs"],"X_uc_R_Q2_over_bound":ratios["D0"],
                                "delta_g_bL_over_bound":ratios["Rb"],"delta_g_tR_over_bound":ratios["tR"]})
    return central


def anchored_thresholds(ev,old_eft,central,reference_dir,amd):
    """Preserve the original matching kernels while updating F1's mass factors."""
    data = deepcopy(old_eft)
    masses = {"D":central["M_D"],"Q":central["M_Q"]}
    powers = {"g_2":4,"f_2":4,"g_3":2,"beta":2,"c_R2F2":6,"c_hpsi":6,"c_4psi":4}
    terms_by_field = {}
    for key,value in data["matching"].items():
        for term in value["mass_terms"]:
            field,old_mass = term["field"],term["mass_GeV"]
            new_mass = masses.get(field,old_mass)
            scale = (old_mass/new_mass)**powers[key]
            term["mass_GeV"] = new_mass
            term["shift"] *= scale
            if key=="c_hpsi":
                for tagged in ("L_shift","R_shift","unaveraged_2x_shift"):
                    term[tagged] *= scale
            term_record = terms_by_field.setdefault(field,{"field":field,"mass":new_mass,"shifts":{}})
            term_record["shifts"][key] = term["shift"]
        delta = sum(t["shift"] for t in value["mass_terms"])
        value["shift"] = delta
        value["unaveraged_2x_shift"] = delta*(2 if key in ("c_hpsi","c_R2F2") else 1)
        value["exact_shift_rational_decimal"] = str(delta)
    data.update(score(ev["parameters"],central,list(terms_by_field.values()),reference_dir,amd))
    return data


def coupled_thresholds(spark,card,central):
    masses = {"S":card["M_S"],"Phi1":card["M_Phi1"],"D":central["M_D"],
              "Phi2":card["M_Phi2"],"Q":central["M_Q"],
              "PQ_radial":(2*card["lambda_PQ"])**0.5*card["f_a"]}
    by_scale = spark["central_trajectory"]
    values = {}
    for key,m in masses.items():
        nearest = min(by_scale,key=lambda r:abs(r["ln_mu"]-log(m)))
        if abs(nearest["ln_mu"]-log(m))>1e-12:
            raise ValueError(f"Missing fresh couplings at {key} threshold")
        values[key] = nearest
    return values


def update_inflation(ev, inflation, axion):
    entry = ev["cosmology"]["inflation"]
    names = ("r","beta_iso","H_star_GeV","mu_star_GeV","Omega_star","mu_3_at_pivot_GeV",
             "mu_HS_at_pivot_GeV","mH2_at_pivot_GeV2","mS2_at_pivot_GeV2","tadpole_at_pivot_GeV3")
    entry.update({n:inflation[n] for n in names})
    entry.update(ns=inflation["n_s"],As=inflation["A_s"],s_star_MP=inflation["s_star_over_MP"],
                 Lambda_uni_vac_GeV=inflation["cutoff_vacuum_GeV"],
                 Lambda_uni_bg_GeV=inflation["cutoff_background_formal_GeV"])
    # Consistent PQ restoration diagnostic with the substituted Hubble rate.
    h = inflation["H_star_GeV"]
    ev["cosmology"]["axion"].update(Omega_h2=axion["Omega_h2_at_mH_800"],m_a_microeV=axion["m_a_microeV"],
                                    H_star_GeV=h,H_star_over_2pi_GeV=h/(2*pi),
                                    pq_restoration_ratio_GH=h/(2*pi*ev["parameters"]["f_a"]))


def update_reheating(evidence, data):
    cosmo = evidence["cosmology"]
    heat,wall = cosmo["reheating"],cosmo["wall"]
    for k,row in data["regimes"].items():
        heat["regimes"][k].update(row["reducer_fields"])
    coherent = heat["regimes"]["coupled_oscillating_condensate"]
    fragment = heat["regimes"]["incoherent_fragmented"]
    tc, tf = coherent["T_reh_GeV"],fragment["T_reh_GeV"]
    m1 = evidence["parameters"]["M_Phi1"]
    fields = ("T_reh_GeV","T_max_GeV","Gamma_total_eq_GeV","S0_at_Treh_GeV","rho_R_eq_GeV4","rho_S_eq_GeV4",
              "m_H_gauge_only_at_Treh_GeV","m_H_thermal_at_Treh_GeV","gamma_H_thermal_at_Treh_GeV",
              "two_mH_over_MS_at_Treh","omega_S_at_Treh_GeV","on_shell_1to2_blocked_at_Treh",
              "gstar_rho_at_Treh","gstar_s_at_Treh")
    heat.update({k:coherent[k] for k in fields})
    lowest = min(r["T_reh_GeV"] for r in heat["regimes"].values())
    heat.update(T_frag_GeV=tf,T_c_Z2_GeV=data["T_c"],H_at_Treh_GeV=coherent["H_eq_GeV"],
                T_reh_min_across_all_regimes_GeV=lowest,z_reheat_max_across_all_regimes=m1/lowest,
                preheating_rate_at_Treh_GeV=coherent["G_pre_eq_GeV"],
                on_shell_1to2_rate_at_Treh_GeV=coherent["G_12_eq_GeV"],
                scattering_2to2_rate_at_Treh_GeV=coherent["G_22_eq_GeV"],
                landau_damping_rate_at_Treh_GeV=sum(coherent[f"{k}_eq_GeV"] for k in ("G_LD_coherent","G_LD_broken","G_bulk")))
    heat["quadrature_verification"].update(bose_grid_points=900,osc_jacobi_nodes=40,
                                         bose_max_rel_err=data["quadrature"]["max_bose_rel_error"],
                                         osc_max_rel_err=data["quadrature"]["max_oscillation_rel_error"])
    phases = {"none":"none","sqrt":"sqrt_one_minus_mH_over_ES_squared","linear":"one_minus_mH_over_ES_squared"}
    statistical = {"bose":"bose","MB":"maxwell_boltzmann"}
    stress = {(n,phases[phase],statistical[stats]):t for n,phase,stats,t in data["stress_grid"]}
    target = heat["tfrag_2to2_sensitivity"]
    for row in target["rows"]:
        t = stress[row["rate_normalization"],row["phase_space"],row["statistics"]]
        row.update(T_frag_GeV=t,T_over_MPhi1=t/m1,rel_to_baseline=t/tf-1)
    control = data["no_2to2"]
    target["no_2to2_control"].update(T_frag_GeV=control,T_over_MPhi1=control/m1)
    low,high = min(stress.values()),max(stress.values())
    target.update(T_frag_max_GeV=high,T_frag_min_GeV=low,T_frag_over_MPhi1_min=min(low,control)/m1,rel_spread=high/low-1)
    wall.update(data["wall"]["convention"])
    physical = data["wall"]["physical_gstar"]
    wall["physical_gstar"].update(T_ann_GeV=physical["T_ann"],T_dom_GeV=physical["T_dom"],
                                 T_ann_over_T_dom=physical["T_ann_over_T_dom"])
    wall.update(T_reh=tc,T_frag_GeV=tf,T_c_unbiased=data["T_c"],
                thermal_Phi1_ratio_Tcoh_over_MPhi1=tc/m1,thermal_Phi1_ratio_Tfrag_over_MPhi1=tf/m1)
    for name, tform in data["formation_GeV"].items():
        wall["histories"][name].update(T_form_GeV=tform,T_form_over_T_ann=tform/wall["T_ann"],
                                        forms_before_annihilation=tform>max(wall["T_ann"],physical["T_ann"]))
    for history, t in (("coherent",tc),("fragmented",tf)):
        for start in ("equilibrium","empty"):
            evidence["kinetics"][f"{history}_{start}_Phi1"]["z_initial"] = m1/t
    return tuple(stress.values())+(control,)


def evaluate(repo,spark,dense,eft_target,inflation,axion,reheating):
    with TemporaryDirectory(prefix="w51-r5-phase2-repairs-") as tmp:
        root = Path(tmp)
        extract(repo,root,TARGET,AMD)
        lane = root/TARGET
        path = lane/"results/evidence.json"
        pristine = read(path)
        target_gate = read(lane/"design_gate.json")
        version = {"F0": (False,False,False), "F1": (True,False,False), "F2": (False,True,False),
                   "F3": (False,False,True), "F123":(True,True,True)}
        if spark is None:
            version = {k:v for k,v in version.items() if not v[0]}
        base_files = {f: (lane/f).read_bytes() for f in ("results/spark_ledger.json","results/spark_boxes.json",
                                                         "results/spark_controls.json","verdict.py")}
        out = {}
        eft_spark = None
        rge_diagnostics = None
        kinetic_diagnostics = {}
        for name,(rg,kin,wilson) in version.items():
            for f,data in base_files.items():
                (lane/f).write_bytes(data)
            evidence = deepcopy(pristine)
            if rg:
                central = update_rge(evidence,target_gate,spark,dense,lane)
                rge_diagnostics = {k:evidence["rge"][k] for k in (
                    "backward_sm_mz_extension","generated_portal","finite_threshold_matching")}
                if wilson:
                    couplings = coupled_thresholds(spark,evidence["parameters"],central)
                    eft_spark = eft(evidence["parameters"],central,couplings,pristine["eft"],lane/"reference",root/AMD)
                    evidence["eft"].update({k:eft_spark[k] for k in ("matching","live_scores","live_scores_2x","controls")})
                else:
                    evidence["eft"] = anchored_thresholds(evidence,pristine["eft"],central,lane/"reference",root/AMD)
            elif wilson:
                evidence["eft"].update({k:eft_target[k] for k in ("matching","live_scores","live_scores_2x","controls")})
            if kin:
                temps = update_reheating(evidence,reheating)
                update_inflation(evidence,inflation["baseline"],axion)
                if rg:
                    phi = coupled_thresholds(spark,evidence["parameters"],central)["Phi1"]
                    refreshed = evidence["rge"]["phi1_state"] | {k:phi[k] for k in ("g1","g2","g3","lH","lP1")}
                    refreshed["gY"] = sqrt(0.6)*refreshed["g1"]
                    sha = digest(refreshed)[0]
                    for key in ("rge","kinetics"):
                        evidence[key].update(phi1_state=refreshed,phi1_state_sha256=sha)
                kinetic = run_kinetics(evidence,target_gate,modes=(F2,),frag_temperatures=temps)
                measurement = kinetic[F2]
                kinetic_diagnostics[name] = measurement
                washout(evidence,kinetic,F2,update_decoupling=True)
                kin_row = evidence["kinetics"]
                for label,pop in measurement["one_gen_number_density_proxy"].items():
                    for method, neff in pop.items():
                        kin_row[label][method]["Delta_N_eff"] = neff
                kin_row.update(Delta_N_eff_1gen_frag=kin_row["fragmented_equilibrium_Phi1"]["Radau"]["Delta_N_eff"],
                               Delta_N_eff_3gen_distributed_frag=measurement["three_gen_distributed_proxy"])
                for tag,row in measurement["initial_bath"].items():
                    kin_row[f"gstar_rho_{tag}"] = row["g_rho"]
                    kin_row[f"gstar_s_{tag}"] = row["g_s"]
                    kin_row[f"phi1_gauge_relaxation_over_H_rad_{tag}"] = row["gauge_over_H_rad"]
                    kin_row[f"phi1_gauge_relaxation_over_H_total_{tag}"] = row["gauge_over_H_total"]
                    kin_row[f"Delta_N_eff_3gen_full_FD_{tag}"] = 3*(target_gate["gstar_s_nu_dec"]/row["g_s"])**(4/3)
                stress = evidence["cosmology"]["reheating"]["tfrag_2to2_sensitivity"]
                stress["baryon_survival_max_eta_B_rel_shift"] = measurement["fragmented_stress_eta_B_max_rel_shift"]
            write(path,evidence)
            result = reducer(lane)
            if (lane/"verdict.py").read_bytes()!=base_files["verdict.py"]:
                raise ValueError("Reducer changed during the child invocation")
            physical = PHYSICAL_NONCLOSURE | {GATE["closure"]}
            out[name] = {"verdict":result["verdict"],"pillars":result.get("pillars",{}),
                         "reason":result.get("reason",""),
                         "physical_counterfactual_complete":result["verdict"] in physical,
                         "scope":{"RGE_coupled_replacement":rg,"fresh_offshell":kin,
                                  "fresh_inflation_and_axion":kin,"fresh_threshold_matching":wilson}}
    return {"baseline":PIN,"target_reducer_sha256":sha256(base_files["verdict.py"]).hexdigest(),
            "sets":out,"eft_on_spark_anchors":eft_spark,"rge_diagnostics":rge_diagnostics,
            "kinetic_diagnostics":kinetic_diagnostics}


if __name__ == "__main__":
    path = RESULTS/"spark_coupled.json"
    t = evaluate(HERE.parents[1],read(path) if path.is_file() else None,read(RESULTS/"dense_69_state.json"),
                 read(RESULTS/"eft_running_target_anchors.json"),read(RESULTS/"covariant_inflation.json"),
                 read(RESULTS/"early_cosmology.json")["axion"],read(RESULTS/"reheating.json"))
    write(RESULTS/"phase2_repair_sets.json",t)
    print({k:(v["verdict"],v["reason"]) for k,v in t["sets"].items()})
