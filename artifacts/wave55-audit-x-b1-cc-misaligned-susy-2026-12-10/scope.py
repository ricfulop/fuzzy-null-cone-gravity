"""R5 versus W49 threshold inputs and exact-model HDE scope checks."""
import json
from math import exp, log, log10, pi, sqrt
from pathlib import Path

from prepare_inputs import get,W54


def run():
    r5=json.loads(get("exploratory/wave51_unified_desert_cosmo_r5/parameters.json"))
    target=json.loads(get(W54+"design_gate.json"))
    pinned={}
    for row in target["b1a"]["pinned_ir_ssb_rungs"]:
        pinned[row["name"]]=dict(tree=row["delta_rho_tree_GeV4"],
             total=sum(row[q] for q in ("delta_rho_tree_GeV4","delta_rho_1loop_CW_GeV4","delta_rho_2loop_GeV4")))
    fa,lpq,ms,ls,mu=(r5[k] for k in ("f_a","lambda_PQ","M_S","lambda_S","mu_3"))
    dpq=-lpq*fa**4/4
    # R5 tensor_rge.py around 1405, fixed couplings and omitted tadpole.
    vs=(-mu/2-sqrt((mu/2)**2+8*ls*ms**2))/(4*ls)
    m0=ls*vs**2+mu*vs/2
    singlet=-m0*vs**2/2+ls*vs**4/4+mu*vs**3/6
    c=target["constants"]
    rho=c["rho_Lambda_obs_GeV4"]
    ew=-(125.2**2)*(246.22**2)/8
    w49_pq=pinned["Axion_PQ_and_Phi1"]
    w4_grav_log=log10(2*c["Lambda_sp_W48_GeV"]**4/(64*pi*pi*rho))
    t=exp(-2*100/sqrt(6))
    V=c["lambda_S_inf"]*(1-t)**2/(4*c["xi_S_inf"]**2)
    deriv=4*t/(sqrt(6)*(1-t))
    log_p=log10(V/(12*pi**2*deriv**2))
    def barrow(c,delta,omega,rad):
        fr=rad/(1-omega)
        B=(2-delta)*c*omega**(1/(2-delta))
        X=1+delta+B+fr
        op=(1-omega)*X
        hp=(-3-fr+omega*X)/2
        return -(1+delta+B)/3,B*(op+delta*hp)/(3*(2-delta))
    def barrow_secant(c,d,o0,r):
        m=1-r-o0
        def evaluate(x,o):
            matter,rad=m*exp(-3*x),r*exp(-4*x)
            E=sqrt((matter+rad)/(1-o))
            B=(2-d)*c*o**(1/(2-d))*E**(d/(2-d))
            w=-(1+d+B)/3
            return o*(1-o)*(-3*w+rad/(matter+rad)),w
        x,o=0.,o0
        step=-log(1.5)/1024
        for _ in range(1024):
            a=evaluate(x,o)[0]
            b=evaluate(x+step/2,o+step*a/2)[0]
            c1=evaluate(x+step/2,o+step*b/2)[0]
            d1=evaluate(x+step,o+step*c1)[0]
            o+=step*(a+2*b+2*c1+d1)/6
            x+=step
        return 3*(evaluate(x,o)[1]-evaluate(0,o0)[1])
    return dict(ir=dict(w49=pinned,r5_pq_tree=dpq,
                        pq_w49_total_to_r5_tree=w49_pq["total"]/dpq,
                        pq_w49_tree_to_r5_tree=w49_pq["tree"]/dpq,
                        pq_r5_dex=log10(abs(dpq)/rho),r5_singlet_tree_fixed_match=singlet,
                        r5_singlet_vev_fixed_match=vs,ew_sm_tree=ew,
                        ew_scope="125.20 GeV Higgs in R5 source, 246.22 GeV from target bench",
                        qcd_scope="no chiral condensate, confinement-scale vacuum term or loop matching in R5 parameters"),
                w4=dict(graviton_loop_dex=w4_grav_log,eternal_inflation_log10_p100=log_p,
                        interaction_params_fitted=3,go_params_fitted=3),
                barrow=dict(in_original_delta_interval=dict(c=.4,delta=.4,omega=.94,rad=.000092,
                             w0_wa=barrow(.4,.4,.94,.000092),secant_wa=barrow_secant(.4,.4,.94,.000092)),
                            extended_control=dict(c=.4,delta=1,omega=.7,rad=0,w0_wa=barrow(.4,1,.7,0))))


if __name__=="__main__":
    (Path(__file__).parent/"results/scope.json").write_text(json.dumps(run(),indent=2)+"\n")
