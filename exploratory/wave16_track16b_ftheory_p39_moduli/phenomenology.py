"""MSSM reference running, operator charges and illustrative lifetimes."""

from fractions import Fraction
from math import exp, log, pi, sqrt

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

MZ = 91.1876
ALPHA_EM_INV = 127.930
SIN2 = 0.23122
ALPHAS = (0.1171,0.1180,0.1189)
SM = (
    np.array([41/10,-19/6,-7]),
    np.array([[199/50,27/10,44/5],[9/10,35/6,12],[11/10,9/2,-26]]),
    np.array([[17/10,1/2,3/2],[3/2,3/2,1/2],[2,2,0]]),
)
MSSM = (
    np.array([33/5,1,-3]),
    np.array([[199/25,27/5,88/5],[9/5,25,24],[11/5,9,14]]),
    np.array([[26/5,14/5,18/5],[6,6,2],[4,4,0]]),
)
# Columns in each Yukawa matrix are top, bottom and tau.
SM_YUK_GAUGE=np.array([[17/20,9/4,8],[1/4,9/4,8],[9/4,9/4,0]])
MSSM_YUK_GAUGE=np.array([[13/15,3,16/3],[7/15,3,16/3],[9/5,3,0]])
SM_YUK=np.array([[9/2,3/2,1],[3/2,9/2,1],[3,3,5/2]])
MSSM_YUK=np.array([[6,1,0],[1,6,1],[0,3,4]])
CHARGE = {
    "Q":(1,1,1,1),"U":(-4,-1,0,-1),"D":(2,-1,0,-1),
    "L":(-3,0,1,0),"E":(6,0,0,0),"Hu":(3,0,1,0),"Hd":(-3,0,1,0),
}
# A tilde means the Hermitian conjugate. Entries carry (6Y, triality,
# weak-center parity, 3B). Explicit contractions are described in report.md.
OPERATORS = [
    (4,"UDD","U D D"), (4,"LQD","L Q D"), (4,"LLE","L L E"),
    (5,"QQQL","Q Q Q L"), (5,"UUDE","U U D E"), (5,"QQQHd","Q Q Q Hd"),
    (5,"QQDdagger","Q Q ~D"), (6,"qqql","Q Q Q L"),
    (6,"duql","~D ~U Q L"), (6,"qque","Q Q ~U ~E"),
    (6,"duue","~D ~U ~U ~E"),
]


def rhs(sm):
    b,B,C=SM if sm else MSSM
    yg=SM_YUK_GAUGE if sm else MSSM_YUK_GAUGE
    yy=SM_YUK if sm else MSSM_YUK

    def evaluate(_t,state):
        gauge_sq=4*pi/state[:3]
        yuk_sq=state[3:]**2
        d_inverse=-b/(2*pi)-(B@gauge_sq-C@yuk_sq)/(32*pi**3)
        d_yuk=state[3:]*(yy@yuk_sq-yg@gauge_sq)/(16*pi*pi)
        return np.concatenate((d_inverse,d_yuk))
    return evaluate


def evolve(sm, log_start, log_end, start, tol):
    result=solve_ivp(rhs(sm), (log_start,log_end),start,
                     method="DOP853",rtol=tol,atol=tol/10,dense_output=True)
    assert result.success
    return result.sol


def run_couplings(alpha_s, susy_scale, tan_beta=10, tol=1e-10):
    initial=np.array([3/5*ALPHA_EM_INV*(1-SIN2), ALPHA_EM_INV*SIN2,1/alpha_s,
                      0.990,0.0165,0.0100])
    split=log(susy_scale)
    low=evolve(True,log(MZ),split,initial,tol)
    dr=low(split).copy()
    dr[:3]-=np.array([0,2,3])/(12*pi)
    cos_beta=1/sqrt(1+tan_beta**2)
    dr[3:]/=[tan_beta*cos_beta,cos_beta,cos_beta]
    high=evolve(False,split,log(5e17),dr,tol)
    cross=brentq(lambda x: high(x)[0]-high(x)[1],log(1e14),log(5e17))
    a1,a2,a3=map(float, high(cross)[:3])
    return {"alpha_s_MZ":alpha_s,"MSUSY_GeV":susy_scale,"tan_beta":tan_beta,
            "M12_GeV":exp(cross),"inverse_alpha_at_M12":[a1,a2,a3],
            "delta3_minus_delta2":a3-a2,"delta2_minus_delta3":a2-a3,
            "alpha3_fractional_mismatch_rel_alpha2":a2/a3-1}


def scalar_charges():
    output=[]
    for dim,name,expression in OPERATORS:
        terms=[]
        for name_or_conjugate in expression.split():
            sign=-1 if name_or_conjugate.startswith("~") else 1
            q,t,w,b=CHARGE[name_or_conjugate.removeprefix("~")]
            assert (2*t+3*w+q)%6==0
            terms.append((sign*q,sign*t,w,sign*b))
        q,t,w,b=map(sum,zip(*terms,strict=True))
        assert q==t%3==w%2==0
        output.append({"dimension":dim,"operator":name,"expression":expression,
                       "sixY":q,"triality_mod3":t%3,"weak_center_mod2":w%2,"threeB":b})
    return output


def kk_structure():
    curves = [
        ("Q",3,2,Fraction(1,6),1),
        ("U",3,1,Fraction(-2,3),1),
        ("D",3,1,Fraction(1,3),3),
        ("L",1,2,Fraction(-1,2),3),
        ("E",1,1,Fraction(1),1),
    ]
    result=[]
    for name,n3,n2,Y,m in curves:
        trace=[Fraction(3,5)*n3*n2*Y**2,
               Fraction(n3,2) if n2==2 else Fraction(),
               Fraction(n2,2) if n3==3 else Fraction()]
        result.append({"matter":name,"class_multiple_in_K3":m,
                       "arithmetic_genus":1+9*m*m,"dynkin_T1_T2_T3":list(map(str,trace)),
                       "vectorlike_pair_b1_b2_b3":[str(2*x) for x in trace]})
    return {"matter_curves":result,
            "adjoint_vector_only_b1_b2_b3":[0,-6,-9],
            "adjoint_vector_plus_one_chiral_each_b1_b2_b3":[0,-4,-6],
            "stack_holomorphic_trivial_bundle_h":[1,0,1],
            "requires_laplacian_and_bundle":True,
            "SU5_breaking_hypercharge_flux_threshold":False}


def proton_data():
    m_p=0.938272
    hbar_GeV_s=6.582119569e-25
    second_per_year=365.25*86400
    expected=[]
    for label,m_m,form,limit in (("e+ pi0",0.13498,0.159/sqrt(2),2.4e34),
                                 ("K+ nu_bar",0.493677,0.0443,5.9e33)):
        prefactor=m_p/(32*pi)*(1-(m_m/m_p)**2)**2*form**2
        years_for_c1=hbar_GeV_s/second_per_year/prefactor
        max_wc=sqrt(years_for_c1/limit)
        scales={"RPV_unit_product_2TeV":1/(2e3)**2,
                "dimension5_unit_coefficient_wino_dressed":0.033/(4*pi)*1e3/(2e3)**2/1e16,
                "dimension6_heavy_exchange_g2half":0.5/(1e16)**2}
        expected.append({"channel":label,"W0_GeV_squared":form,"bound_years":limit,
                         "prefactor_GeV5":prefactor,"infrared_C6_limit_GeV_minus2":max_wc,
                         "RPV_product_max_2TeV_for_unit_conversion":max_wc*(2e3)**2,
                         "equal_RPV_couplings_max_2TeV":sqrt(max_wc*(2e3)**2),
                         "min_overall_scale_for_C6_equals_inverse_scale_squared_GeV":1/sqrt(max_wc),
                         "illustrative_lifetimes_years":{
                             key:years_for_c1/coefficient**2 for key,coefficient in scales.items()}})
    return expected


def evaluate():
    cases=[run_couplings(alpha_s,scale) for scale in (1e3,2e3,1e4) for alpha_s in ALPHAS]
    center=run_couplings(0.1180,2e3)
    tight=run_couplings(0.1180,2e3,tol=3e-12)
    assert abs(center["delta3_minus_delta2"]-tight["delta3_minus_delta2"])<1e-7
    return {"couplings":{"benchmark":center,"alpha_s_and_susy_scale_scan":cases,
                         "scheme":"two-loop gauge plus one-loop third-family Yukawas, SM MSbar to common MSSM DRbar threshold, no individual superpartner thresholds",
                         "matching_convention":"alpha_i^-1 EFT = tau_K + Delta_i"},
            "KK_threshold_structure":kk_structure(),"proton_operators":scalar_charges(),"proton":proton_data()}
