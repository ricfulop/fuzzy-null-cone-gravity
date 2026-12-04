"""Exact shape bounds and clearly scoped effective-action diagnostics."""

from fractions import Fraction as F
from math import pi, sqrt

from geometry import dot, integral, representative

J_STAR = (1,1,3,1,3,3,4,6)
# The coefficients below express each non-tight wall as a nonnegative
# integral combination of the tight walls, ordered lexicographically.
WALL_CERTIFICATE = (
    (4,0,0,0,0,0,0,0,2,1),
    (4,0,0,0,0,0,0,6,2,1),
    (0,2,0,0,0,0,0,0,0,1),
    (0,2,0,0,4,0,0,0,0,1),
    (0,2,6,0,4,0,0,0,0,1),
    (4,0,0,0,0,0,2,6,2,1),
    (0,0,0,0,0,0,0,0,2,1),
)


def stretch_certificate(rows):
    walls=sorted({tuple(row["basis_intersections"]) for row in rows})
    assert all(dot(row,J_STAR)>=1 for row in walls)
    tight=[row for row in walls if dot(row,J_STAR)==1]
    loose=[row for row in walls if dot(row,J_STAR)>1]
    for row,weights in zip(loose,WALL_CERTIFICATE,strict=True):
        assert min(weights)>=0
        assert tuple(dot(weights,column) for column in zip(*tight,strict=True))==row
    return tight,loose


def evaluate(g):
    k3=g["K3"]
    c=-g["push_c3_coefficient_of_K2"]
    tight,loose=stretch_certificate(g["wall_rows"])
    tensor={tuple(row[:3]):row[3] for row in g["D_tensor_nonzero"]}
    ks=[1]*11
    star=representative(J_STAR)
    tau_star=F(integral(tensor,ks,star,star),2)
    pi_lower,pi_upper=F(314,100),F(22,7)
    thresholds=(F(1,20),F(1,10),F(3,20),F(1,5))
    scan=[]
    for tau in (24,25,26):
        # C = J^3, B = K J^2, A = K^2 J, and D = K^3.
        # C^2 D <= B^3 and A^2 >= D B. Equality for proportional J,K.
        v2=F((2*tau)**3,36*k3)
        gks_ratio_times_4pi2=F(c*k3,32*tau)
        r=gks_ratio_times_4pi2/(4*pi*pi)
        lo=gks_ratio_times_4pi2/(4*pi_upper**2)
        hi=gks_ratio_times_4pi2/(4*pi_lower**2)
        assert hi<min(thresholds)
        scan.append({"alpha_inv_tree":tau,"volume_supremum":sqrt(v2),
                     "volume_supremum_squared":str(v2),
                     "gks_ratio_infimum":r,"ratio_times_4pi2":str(gks_ratio_times_4pi2),
                     "infimum_rational_bracket":[str(lo),str(hi)],
                     "has_points_below":[float(x) for x in thresholds]})
    interior=tuple(100*k+j for k,j in zip(g["K_basis"],J_STAR,strict=True))
    inside=representative(interior)
    A=integral(tensor,ks,ks,inside)
    B=integral(tensor,ks,inside,inside)
    C=integral(tensor,inside,inside,inside)
    r_inside_times_4pi2=F(c*A*B,32*C*26)
    assert r_inside_times_4pi2/(4*pi_lower**2)<min(thresholds)
    chi_cover=2*len(g["maximal_cones"])-2*g["c2_K"]-4*k3
    chi_eff=chi_cover+4*k3
    v_max=scan[-1]["volume_supremum"]
    zeta3=1.2020569031595943
    return {
        "status":"HOLD full P39 route. KILL recommendation for classical weak-coupling unit-stretched KKLT/LVS at the specified tree coupling.",
        "scope":"Smooth Appendix B.4 base, Einstein volumes in ell_s=2pi sqrt(alpha') units, tree alpha_inv=tau_K and no large thresholds.",
        "geometry_file":"p39_geometry_16b.json",
        "normalized_c3":"pi_* c3(Y4)=-10 K^2; GKS Eq. (3.17) v_GKS=2pi J_E, ratio=10 (K^2 J_E)/(96 (2pi)^2 V_E)",
        "control_scan":scan,
        "all_cone_gks_obstruction_at_requested_thresholds":False,
        "explicit_interior_ratio_witness":{"unscaled_J_basis":interior,
                                            "scale_factor_squared":str(F(52,B)),
                                            "K2_J_unscaled":A,"K_J2_unscaled":B,"J3_unscaled":C,
                                            "ratio_times_4pi2":str(r_inside_times_4pi2),
                                            "relative_correction":r_inside_times_4pi2/(4*pi*pi)},
        "stretch":{"J_star_basis":J_STAR,"tight_rows":tight,"loose_rows":loose,
                   "loose_from_tight":WALL_CERTIFICATE,"tau_min_at_unit_stretch":str(tau_star),
                   "max_min_invariant_curve_E_area":sqrt(F(26,1)/tau_star),
                   "max_min_invariant_curve_E_area_squared":str(F(26,1)/tau_star),
                   "max_min_invariant_curve_string_area_for_uniform_gs_le_1":sqrt(F(26,1)/tau_star)},
        "placeholder_flux":{"chi_over_24":str(F(g["fourfold"]["euler"],24)),
                            "Q_chirality":str(F(45,2*k3)),
                            "N_D3_initial_after_chirality":str(F(g["fourfold"]["euler"],24)-F(45,2*k3)),
                            "h31":g["fourfold"]["h31"]},
        "weak_coupling_double_cover_sensitivity_only":{
            "chi_smooth_cover":chi_cover,"chi_shifted":chi_eff,
            "gs_to_xi_over_cover_volume_at_tau26":{
                str(gs):-chi_eff*zeta3/(4*(2*pi)**3*v_max*gs**1.5)
                for gs in (0.01,0.05,0.1,0.3,1.0)}},
        "auxiliary_toric_instanton_ansatz":{"candidate_divisors":[2,6,11],
                                            "charge_rank":3,"axionic_nullity_at_least":5,
                                            "stationary_point":None},
        "g_s":None,"V_E_vacuum":None,"tau_i_vacuum":None,"M_s_GeV":None,
        "M_KK_lowest_GeV":None,"M_KK_cycle":None,"species_scale_GeV":None,
        "m_3_over_2_GeV":None,"full_hessian_spectrum":None,"C5_matching_gap_GeV":None,
        "species_rule":"Count species below Lambda including KK multiplicities. If one tower has d equal-radius directions, N(Lambda)=g A_d (Lambda/M_KK)^d and Lambda=[M_Pl^2 M_KK^d/(g A_d)]^(1/(d+2)) until another tower enters. For isotropic torus Weyl proxy d=6 and A_6=pi^3/6 up to spectrum and lattice conventions. No numerical tower inference from V alone."
    }
