"""Independent Wave 50 scale checks and isolated sensitivity replay."""
import itertools
import math

from scipy.integrate import quad
from scipy.optimize import brentq

from horizon import W50,child,load


def ledger(repo):
    old=load(repo/W50/"results/h3.json")
    anchor=load(repo/"exploratory/wave49_cinf_eikonal_3pm_bridge/results/e1.json")["species"]["horizons"]["100.5"]["root_gev_250"]
    comp=load(repo/"exploratory/wave50_unified_desert_cosmo_z2fix/results/toe_parameter_card.json")["Lambda_sp"]
    mp=2.43536e18
    lp=1/math.sqrt(8*math.pi)
    fraction=1-1/math.sqrt(8)
    thermal=1-(27/47)**1.5
    def rho(u):
        return math.exp(-1/(1-((u-1.75)/.75)**2))
    norm=quad(rho,1,2.5,epsabs=1e-13)[0]
    out={}
    for name,w,ns,nf,nv,lam in (("W_292",292,4,48,12,anchor),
        ("W_411",411,15,84,12,anchor*math.sqrt(292/411)),
        ("M_SMG",411,15,84,12,3.29e15)):
        r=mp/lam
        area=4*math.pi*(r/lp)**2
        mbh=r/(2*lp**2)
        mdot=ns*2.02e-4+nf*1.13e-4+nv*4.60e-5+5.2e-6
        g=ns+7*nf/4+2*nv+2
        sb=9*g/(40960*math.pi)
        lifetime=(mbh*lp)**3/(3*mdot)
        time_conversion=lp*6.582119569e-25/mp
        def optical(q):
            mass2=1/r**2
            def f(u):
                log=math.log(q*q/(u*mass2))
                return rho(u)*math.pi/(4*log)*math.exp(-(lp**2*q)**2*u*mass2/(2*log))
            return lp**2*q*q*quad(f,1,2.5,epsabs=1e-16,epsrel=1e-12)[0]/norm
        onset=brentq(lambda q: optical(q)-1,mbh,mbh*1000,xtol=1e-8)
        cell=(r/lp)**2
        calc={"W":w,"Ns":ns,"Nf":nf,"Nv":nv,"g_star_eff":g,"lambda_sp_GeV":lam,
              "lambda_sp_over_M_P":1/r,"ell_UV_M_P_inv":r,"ell_UV_planck":r/lp,
              "ell_UV_meters":1.973269804e-16/lam,"a_cell_planck":cell,"A_min_planck":area,
              "headroom_vs_200ln2":cell/(200*math.log(2)),
              "headroom_vs_sector_bound":cell/(4*(nf+2)*math.log(2)),
              "k_min_p3d":int(area/4),"p_min_p3d":int(area/4)+2,
              "N_cells_continuum_4pi":4*math.pi,"N_cells_at_A_min":16,"S_BH_at_A_min":area/4,
              "M_BH_min_M_P":mbh,"M_BH_min_GeV":mbh*mp,"alpha_evap_page76":mdot,
              "alpha_evap_sb":sb,"t_evap_planck":lifetime,"t_evap_sb_planck":lifetime*mdot/sb,
              "t_evap_seconds":lifetime*time_conversion,
              "t_Page_half_entropy_planck":lifetime*fraction,
              "t_Page_half_entropy_seconds":lifetime*fraction*time_conversion,
              "t_Page_thermal_planck":lifetime*thermal,
              "t_Page_thermal_seconds":lifetime*thermal*time_conversion,
              "page_half_entropy_fraction":fraction,"page_thermal_fraction":thermal,
              "sqrt_s_Rs_eq_ell_UV_M_P":mbh,"sqrt_s_BH_onset_M_P":onset,
              "A_Pl_at_BH_onset":2*onset**2}
        ref=(old["reference_rungs"] if name=="M_SMG" else old["ledgers"])[name]
        errors={k:abs(v/ref[k]-1) for k,v in calc.items()}
        out[name]={"values":calc,"relative_errors":errors,"independent_onset_residual":abs(optical(onset)-1)}
    return {"rows":out,"cross_ratio_lambda":out["W_411"]["values"]["lambda_sp_GeV"]/anchor,
            "cross_ratio_area":out["W_411"]["values"]["A_min_planck"]/out["W_292"]["values"]["A_min_planck"],
            "other_baseline_GeV":comp,"relative_to_unified":out["W_411"]["values"]["lambda_sp_GeV"]/comp-1}


REPAIR_SCRIPT=r"""
import copy,json,sys
from pathlib import Path
root=Path(sys.argv[1])
sys.path.insert(0,str(root))
from verdict import evaluate
h1,h2,h3=[json.loads((root/'results'/f'h{i}.json').read_text()) for i in range(1,4)]
selected=sys.argv[2]
before=evaluate(h1,h2,h3)
if '1' in selected:
    h1['principal3d_high_area']['sparse_vs_dense_max_err']=float(sys.argv[3])
if '2' in selected:
    h2['multiregge']['hhhhh']['mhv']['cinf_regge_exponent']=float(sys.argv[4])
if '3' in selected:
    x=h3['ledgers']['W_411']
    x['lambda_sp_GeV']=float(sys.argv[5])
after=evaluate(h1,h2,h3)
return_values={}
for name in ('ignore_reference_rung','ignore_trajectory_endpoint','ignore_contour_mismatch','accept_negative_residual'):
    a,b,c=copy.deepcopy((h1,h2,h3))
    if name=='ignore_reference_rung':
        del c['reference_rungs']
    elif name=='ignore_trajectory_endpoint':
        a['page_curve_by_species']['W_292']['trajectory'][-1]['S_rad']=1e-6
        a['page_curve_by_species']['W_292']['trajectory'][-1]['S_QES_min_bound']=1
    elif name=='ignore_contour_mismatch':
        b['massive_regge_factorization']['levels'][0]['contour_pole_match_err']=1e20
    else:
        b['collinear_factorization']['hhhhh']['mhv']['collinear_rel_err']=-1e-13
    return_values[name]=evaluate(a,b,c)
print(json.dumps({'baseline':before,'evaluation':after,'sensitivity':return_values}))
"""


def replay(repo,dense_residual,regge_exponent,other_baseline):
    out={}
    for n in range(4):
        for subset in itertools.combinations("123",n):
            label="F"+("".join(subset) or "0")
            out[label]=child(repo,REPAIR_SCRIPT,repo/W50,label,dense_residual,regge_exponent,other_baseline)
    return out
