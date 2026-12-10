"""Trace Wave 50 report values to the archived quantities and source-selected limits."""
import ast
import math
from decimal import Decimal
import re
import subprocess

from horizon import W50,load

PATTERN=re.compile(r"[+-]?\d[\d,]*(?:\.\d+)?(?:\s*\\times\s*10\^\{[-+]?\d+\})?")


def numbers(text):
    return list(PATTERN.finditer(text.replace("{,}",",")))


def printed(token):
    token=token.replace(",","")
    if re.fullmatch(r"[+-]?10\^\{[-+]?\d+\}",token):
        token=("-1e" if token.startswith("-") else "1e")+token.split("{")[1][:-1]
    if "\\times" in token:
        mantissa,exp=token.split("\\times")
        token=mantissa.strip()+"e"+exp.strip()[4:-1]
    return Decimal(token)


def run(repo):
    root=repo/W50
    lines=(root/"report.md").read_text().splitlines()
    h1,h2,h3=[load(root/"results"/f"h{i}.json") for i in range(1,4)]
    gate=load(root/"design_gate.json")
    sp=h1["species_sectors"]
    pg=h1["page_curve_by_species"]
    cl=h1["c_log_analysis"]
    ss=h2["soft_theorems"]
    coll=h2["collinear_factorization"]
    mass=h2["massive_regge_factorization"]
    mr=h2["multiregge"]
    results=[]

    def item(line,token,value,source):
        decimal=printed(token)
        wanted=Decimal(str(value))
        quantum=Decimal(1).scaleb(decimal.as_tuple().exponent)
        error=abs(decimal-wanted)
        results.append({"line":line,"printed":token,"archive":value,"selector":source,
                        "within_rounding":error<=quantum/2})

    def match(line,token,value,source):
        assert token in lines[line-1].replace("{,}",","),(line,token)
        item(line,token,value,source)

    def tables(line,fields,rows,section):
        cells=lines[line-1].split("|")[2:-1] if line!=35 else lines[line-1].split("|")[-4:-2]
        for cell,(key,row) in zip(cells,rows):
            vals=numbers(cell)
            assert len(vals)==len(fields),(line,vals,fields)
            for value,field in zip(vals,fields):
                item(line,value.group(),row[field],f"{section}.{key}.{field}")

    for line,fields in {
        29:("Ns","Nf","Nv"),30:("lambda_sp_GeV",),31:("a_cell_planck",),
        32:("headroom_vs_200ln2",),33:("headroom_vs_sector_bound",),34:("A_min_planck",),
        35:("bh_area_law_top_rel_err",),
    }.items():
        tables(line,fields,sp.items(),"h1.species_sectors")
    for line,key in {36:"c_log_gc_ii1",37:"c_log_mc_fixed_n",38:"sen_1loop_bulk_matter_reference"}.items():
        tables(line,(key,),[(w,cl[w]) for w in sp],"h1.c_log_analysis")
    for line,(sec,hel) in enumerate(((x,y) for x in gate["h2"]["sectors"] for y in ("mhv","split")),73):
        suffix=f"{sec}.{hel}"
        values=[]
        block=ss[sec][hel]
        keys=("soft_graviton_s0_rel_err","soft_graviton_s1_rel_err","soft_photon_s0_rel_err") if sec=="hh_g_psipsi" else ("s0_rel_err","s1_rel_err")
        values.extend((block[k],f"h2.soft_theorems.{suffix}.{k}") for k in keys)
        values.append((coll[sec][hel]["collinear_rel_err"],f"h2.collinear_factorization.{suffix}.collinear_rel_err"))
        values.extend((mr[sec][hel][k],f"h2.multiregge.{suffix}.{k}") for k in ("cinf_regge_exponent","gr_tree_exponent"))
        measured=numbers("|".join(lines[line-1].split("|")[3:-1]))
        assert len(measured)==len(values)
        for m,(value,selector) in zip(measured,values):
            item(line,m.group(),value,selector)
    ledgers=[*h3["ledgers"].items(),*h3["reference_rungs"].items()]
    for line,fields in {
        102:("lambda_sp_GeV",),103:("lambda_sp_over_M_P",),104:("ell_UV_planck",),
        105:("a_cell_planck",),106:("A_min_planck",),107:("N_cells_at_A_min",),
        108:("S_BH_at_A_min",),109:("M_BH_min_M_P",),110:("page_half_entropy_fraction",),
        111:("t_evap_planck","t_evap_seconds"),112:("t_Page_half_entropy_planck","t_Page_half_entropy_seconds"),
        113:("sqrt_s_BH_onset_M_P",),
    }.items():
        tables(line,fields,ledgers,"h3")
    def add(line,section,values):
        for token,field in values:
            v=section
            for k in field.split("."):
                v=v[int(k)] if isinstance(v,list) else v[k]
            match(line,token,v,field)
    principal=h1["principal3d_high_area"]
    add(42,principal,[("5.55 \\times 10^{-17}","sparse_vs_dense_max_err"),("0.0","high_area_rungs.0.sparse_vs_dense_max_err"),("0.0","high_area_rungs.1.sparse_vs_dense_max_err")])
    add(43,principal,[("8.43 \\times 10^{-16}","high_area_rungs.1.ir_hermiticity_max")])
    add(44,principal,[("0.8652","control_rungs.0.single_subdominance_ratio"),("5.94 \\times 10^{-5}","high_area_rungs.0.single_subdominance_ratio"),("2.97 \\times 10^{-5}","high_area_rungs.1.single_subdominance_ratio"),
                      ("2.770","control_rungs.0.two_subdominance_ratio"),("1.89 \\times 10^{-4}","high_area_rungs.0.two_subdominance_ratio"),("9.43 \\times 10^{-5}","high_area_rungs.1.two_subdominance_ratio")])
    add(50,sp,[("0.01539","W_292.finite_area_alpha_residual"),("0.02353","W_411.finite_area_alpha_residual")])
    add(51,h1["theorem_a_boundary"],[("1.48 \\times 10^{-15}","identity_residual_max"),("2.121","min_d_over_l"),("0.99787","top_shell_weight_min"),("28.98","measured_edge_norms_A.128"),("193.41","uv_edge_norm_high")])
    add(55,cl,[("1.00 \\times 10^{-3}","gamma_clock_digamma_max_err"),("5.00 \\times 10^{-4}","gamma_clock_beta_invariance_max_err"),("-2.8464","clock_offset_k4_nats")])
    add(56,pg["W_292"],[("256","D_cav"),("256","D_rad"),("50.265","E_max_BY"),("0.61722","G_q_min_eig")])
    match(56,"3.88 \\times 10^{-13}",max(x["G_q_unitarity_err"] for x in pg.values()),"max G_q_unitarity_err")
    for line,w,vals in [(57,"W_292",["2.1606","1.04","9.99","3.86"]),(58,"W_411",["2.1037","6.66","1.78","4.50"])]:
        peak,sfinal,schmidt,kms=vals
        add(line,pg[w],[("0","S_rad_initial"),(peak,"S_rad_peak"),("4","S_rad_peak_step"),
                        (sfinal+" \\times 10^{"+("-14" if line==57 else "-16")+"}","S_rad_final"),
                        (schmidt+" \\times 10^{"+("-16" if line==57 else "-15")+"}","max_schmidt_parity_err"),
                        (kms+" \\times 10^{-15}","kms_modular_flow_err"),("+0.2426","min_coarse_GSL_step")])
    add(57,pg["W_292"],[("2.7726","trajectory.4.S_QES_min_bound")])
    add(59,h1["continuous_ii1_gsl"],[("-0.83683","cooled_Delta_A_over_4Gh"),("+1.47026","cooled_Delta_S_bulk"),
                    ("+0.63342","cooled_Delta_S_gen"),("+0.63342","cooled_Delta_S_II1_continuous"),
                    ("1.58 \\times 10^{-14}","abs_err_GSL_vs_continuous_II1"),
                    ("7.52 \\times 10^{-37}","max_traciality_err"),("2.89 \\times 10^{-15}","tr_Pi_minus_1_err")])
    add(60,h1["tripartite_gluing_ssa"],[("108","glued_dim"),("2.22 \\times 10^{-16}","decoupled_additivity_err"),
                ("0.01453","mutual_info_L_R"),("0.04070","mutual_info_LS_R"),("+0.02355","strong_subadditivity_margin")])
    add(61,h1["negative_controls"],[("5.5452","W_292.hawking_nonunitary_final_nats"),("5.5452","W_411.hawking_nonunitary_final_nats"),("-0.07735","naive_metric_re_p0_min_eig")])
    add(69,ss,[("9.65 \\times 10^{-69}","momentum_conservation_max_err")])
    dsoft=h2["double_soft_bms"]
    add(85,dsoft,[("1.65 \\times 10^{-15}","same_helicity_commutator_rel_err")])
    add(86,dsoft,[("0.20058","opposite_helicity_bms_magnitude"),("2.15 \\times 10^{-13}","opposite_helicity_bms_rel_err"),("3.65 \\times 10^{-37}","cinf_vs_gr_bms_shift_max")])
    add(87,dsoft,[("2.42 \\times 10^{-21}","spurious_double_pole_max_residual"),("1.91 \\times 10^{-32}","spurious_contact_pole_max_residual")])
    for j,(contour,soft) in enumerate(zip(("1.08","1.51","1.79"),("1.44","2.83","2.45"))):
        add(89,mass,[(contour+" \\times 10^{-16}",f"levels.{j}.contour_pole_match_err")])
        add(90,mass,[(soft+" \\times 10^{"+("-50","-34","-33")[j]+"}",f"levels.{j}.soft_residue_match_max_rel_err")])
    match(89,"5.25 \\times 10^{-18}",max(x["spurious_double_pole_err"] for x in mass["levels"]),"max spurious_double_pole_err")
    for j,row in enumerate((("1.000",),("0.3364","0.1333","0.0303"),("0.1587","0.1011","0.0513","0.0185","0.0037"))):
        add(91,mass,[(token,f"levels.{j}.pw_norms.{i}") for i,token in enumerate(row)])
    match(91,"-5.89 \\times 10^{-15}",min(x["min_pw_residue_norm"] for x in mass["levels"]),"min partial-wave norm")
    add(91,mass,[("3.22 \\times 10^{-163}","cinf_edge_probe_val")])
    add(92,h2["negative_control"],[("2.64 \\times 10^{13}","injected_soft_rel_err"),("-1.000","injected_min_residue_norm")])
    add(115,h3["cross_ratios"],[("0.8428892496","lambda_411_over_292"),("1.4075342466","A_min_411_over_292")])
    ver=load(root/"results/verdict.json")
    lean=load(root/"results/lean.json")
    transport=load(root/"results/spark_ledger.json")
    for line,token,value,key in [
        (3,"10",len(ver["flags"]),"verdict total"),
        (3,"10",sum(ver["flags"].values()),"verdict passed"),
        (3,"0",len(ver["failed"]),"verdict failed"),
        (6,"0",transport["paid_usd"],"paid_usd"),
        (6,"45.31",transport["wall_s"],"wall_s"),
        (6,"246.07",transport["summed_rss_mb"],"summed_rss_mb"),
        (6,"96.49",transport["rss_self_mb"],"rss_self_mb"),
        (6,"149.59",transport["rss_children_mb"],"rss_children_mb"),
        (6,"3",transport["max_workers"],"max_workers"),
        (6,"2",transport["omp_num_threads"],"omp_num_threads"),
        (6,"2",transport["openblas_num_threads"],"openblas_num_threads"),
        (123,"15",lean["theorem_count"],"theorem_count"),(123,"15",lean["mutations_killed_count"],"mutations_killed_count"),
        (123,"100",100*lean["mutation_kill_rate"],"mutation_kill_percent"),
    ]:
        match(line,token,value,key)
    # Numerical gates and repeated executive quantities.
    match(15,"1.04 \\times 10^{-14}",max(p["S_rad_final"] for p in pg.values()),"max final entropy")
    match(17,"5.93 \\times 10^{-14}",max(v for sector in gate["h2"]["sectors"]
          for hel in ("mhv","split") for k,v in ss[sector][hel].items()
          if k!="ref_spinor_independence_err"),"max archived soft residual")
    match(17,"1.6568",max(r[hel]["cinf_regge_exponent"] for key,r in mr.items()
          if key in gate["h2"]["sectors"] for hel in ("mhv","split")),"max archived transfer fit")
    match(17,"1.95",gate["h2"]["multiregge_exponent_max"],"design.h2.multiregge_exponent_max")
    match(31,"138.63",200*math.log(2),"cell entropy bound")
    match(32,"100",gate["h1"]["species_cell_headroom_min"],"design.h1.species_cell_headroom_min")
    match(35,"10^{-3}",gate["h1"]["bh_area_law_rel_tol"],"design.h1.bh_area_law_rel_tol")
    match(36,"0.02",gate["h1"]["c_log_abs_tol"],"design.h1.c_log_abs_tol")
    match(44,"10^{-2}",gate["h1"]["p3d_subdominance_ratio_max"],"design.h1.p3d_subdominance_ratio_max")
    match(55,"2 \\times 10^{-3}",gate["h1"]["gamma_clock_digamma_tol"],"design.h1.gamma_clock_digamma_tol")
    match(55,"10^{-3}",gate["h1"]["gamma_clock_beta_invariance_tol"],"design.h1.gamma_clock_beta_invariance_tol")
    match(56,"0.5",gate["h1"]["gq_min_eig_floor"],"design.h1.gq_min_eig_floor")
    match(61,"5.0",gate["h1"]["hawking_nonunitary_final_min_nats"],"design.h1.hawking_nonunitary_final_min_nats")
    match(61,"-0.01",gate["h1"]["naive_metric_tamper_max_eig"],"design.h1.naive_metric_tamper_max_eig")
    match(82,"5.48 \\times 10^{-14}",ss["hh_g_psipsi"]["mhv"]["soft_graviton_s1_rel_err"],"mixed graviton S1 relative")
    match(91,"-10^{-12}",gate["h2"]["massive_min_norm_tol"],"design.h2.massive_min_norm_tol")
    match(91,"1.001",gate["h2"]["massive_cinf_edge_probe"],"design.h2.massive_cinf_edge_probe")
    match(91,"10^{-100}",gate["h2"]["massive_cinf_edge_tol"],"design.h2.massive_cinf_edge_tol")
    match(92,"0.1",gate["h2"]["neg_ctrl_min_soft_err"],"design.h2.neg_ctrl_min_soft_err")
    match(92,"-10^{-6}",gate["h2"]["neg_ctrl_max_residue_norm"],"design.h2.neg_ctrl_max_residue_norm")
    match(100,"3.29 \\times 10^{15}",gate["constants"]["M_SMG_GeV"],"design.constants.M_SMG_GeV")
    h1_ast=ast.parse((root/"h1_horizon_page.py").read_text())
    task_rows=next(node.value for node in ast.walk(h1_ast)
                   if isinstance(node,ast.Assign) and any(
                       isinstance(t,ast.Name) and t.id=="p3d_tasks" for t in node.targets))
    actual_schedule=[list(row) for row in ast.literal_eval(task_rows)]
    # Repeated headline values and mathematical labels are covered by their
    # primary numeric rows. The remaining prose-only assertions are below.
    return {"comparison_count":len(results),"checks":results,
            "semantic_checks":{
                "line_6_snapshot_bytes":len(subprocess.check_output(["git","archive","--format=tar.gz",transport["commit"]],cwd=repo)),
                "line_40_and_42_dense_comparison_schedule":actual_schedule,
                "line_50_actual_areas":[2**k for k in range(21,31)],
                "line_51_high_area_edge_pair":[x["uv_edge_full_comm_norm"] for x in principal["high_area_rungs"]],
                "line_35_fit_max_areas":[max(r["A_actual"] for r in cl[w]["rows"]) for w in sp],
                "line_17_max_single_soft":max(v for s in gate["h2"]["sectors"] for h in ("mhv","split")
                    for k,v in ss[s][h].items() if k!="ref_spinor_independence_err"),
                "line_123_lean_import_sorry_warning_counts":[lean[k] for k in ("imports","sorry","warnings")],
            }}
