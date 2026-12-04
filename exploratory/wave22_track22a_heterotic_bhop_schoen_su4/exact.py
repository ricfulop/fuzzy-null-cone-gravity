"""Integer topology, split-side Leray arithmetic, Spin weights and EFT charges."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product

from gate import CHARACTERS, FAMILY, VECTOR, add, classify, inverse, p1_cohomology, project, spectrum

TAU1, TAU2, PHI = (1, 0, 0), (0, 1, 0), (0, 0, 1)
WALLS = [
    (-1, -2, 2), (2, -2, -1), (2, -5, 1), (-4, 1, 2), (-1, 1, -1),
    (-2, 2, 0), (-2, -1, 2), (1, -4, 2), (1, -1, -1),
]
TRIPLES = {(0, 0, 1): 3, (0, 1, 1): 3, (0, 1, 2): 9}


def triple(first, second, third):
    return sum(first[i]*second[j]*third[k]*TRIPLES.get(tuple(sorted((i,j,k))), 0)
               for i, j, k in product(range(3), repeat=3))


def pair_four(class4, divisor):
    return sum(n*triple(a, b, divisor) for n, a, b in class4)


def slope(divisor, kahler):
    return triple(divisor, kahler, kahler)


def topology():
    length = (3, 6)
    t1sq = (TAU1, TAU1)
    t2sq = (TAU2, TAU2)
    mixed = (TAU1, TAU2)
    twist = (-1, 1, 0)
    neg_twist = (1, -1, 0)
    # ch2(W_i) = -length_i pt_i, and ch2(2 x L) = c1(L)^2.
    c2_visible = [
        (length[0], *t1sq), (length[1], *t2sq),
        (-2, *t1sq), (-2, *t2sq), (4, *mixed),
    ]
    c2_tangent = [(12, *t1sq), (12, *t2sq)]
    remainder = c2_tangent + [(-n, a, b) for n, a, b in c2_visible]
    ch3 = sum(Fraction(triple(a, a, a), 3) - n*triple(t, t, a)
              for a, n, t in ((twist, length[0], TAU1), (neg_twist, length[1], TAU2)))
    witness = (6, 9, 3)
    # H^2(surface) trace is e(fixed locus)-2; e is 3 for each nonidentity.
    rank_surface_invariants = (10 + 8*(3-2))//9
    h11_cover = 2*10-1
    h11_quotient = 2*rank_surface_invariants-1
    integral_basis = ((1,-1,0),(3,0,0),PHI)
    quotient_free = [[int(Fraction(pair_four(c,d),9)) for d in integral_basis]
                     for c in (c2_tangent,c2_visible,remainder)]
    return {
        "hodge_cover": [h11_cover, h11_cover], "hodge_quotient": [h11_quotient, h11_quotient],
        "euler_cover_and_quotient": [0, 0], "rank_visible": 2+2, "determinant_character": [0, 0],
        "c3_visible_cover": int(2*ch3), "index_cover": int(ch3), "index_families": int(-ch3/9),
        "c2_T_cover_pairings": [pair_four(c2_tangent, d) for d in (TAU1,TAU2,PHI)],
        "c2_V_cover_pairings": [pair_four(c2_visible, d) for d in (TAU1,TAU2,PHI)],
        "remainder_cover_pairings": [pair_four(remainder, d) for d in (TAU1,TAU2,PHI)],
        "quotient_integral_divisor_basis_pullbacks": [list(d) for d in integral_basis],
        "c2_T_c2_V_and_remainder_quotient_free_pairings": quotient_free,
        "remainder_cover_coefficients": [12-length[0]+2, 12-length[1]+2, -4],
        "polarization_cover": list(witness),
        "sufficient_wall_slopes": [slope(d,witness) for d in WALLS],
        "direct_V1_wall_check": [slope(twist,j) for j in ((2,3,1),(2,2,1),(3,2,1))],
        "subline_same_fibre_degrees_V1_slope": slope((-1,1,-2),witness),
        "visible_bogomolov_c2_dot_J": pair_four(c2_visible,witness),
        "hidden_target_bogomolov_c2_dot_J": pair_four(remainder,witness),
        "fivebrane_only_negative_pairing": pair_four(remainder,(1,1,1)),
        # Quotient rational basis pulls back to (tau1,tau2,phi).
        # This is just the rational free part; the ordered coefficients are marks.
        "hidden_followup": hidden_followup(remainder, c2_tangent),
    }


def hidden_followup(remainder, c2_tangent):
    # 1301.6767, E8 embedding index 1. For L+L* with L=O(1,2,3)
    # use the integral cover pullback tau1+2*tau2+3*phi.
    line = (1,2,3)
    hidden_c2 = [(-1, line, line)]
    total = remainder + [(-n,a,b) for n,a,b in hidden_c2]
    fivebrane = [Fraction(pair_four(total,d),9) for d in (TAU1,TAU2,PHI)]
    assert all(value.denominator == 1 for value in fivebrane)
    fivebrane = [int(value) for value in fivebrane]
    index = [
        int(Fraction(n**3*triple(line,line,line),54)
            + Fraction(n*pair_four(c2_tangent,line),108))
        for n in (1,2)
    ]
    # Solve the truncated FI equation exactly for a3 at rational a1,a2,lambda.
    lam = Fraction(62,125)
    left, right = Fraction(109,100), Fraction(112,100)
    a3 = (-2*left**2-right**2-24*left*right-108*lam**2-108*lam+117)/(6*(2*left+right))
    kahler = (left,right,a3)
    weighted = sum(a*b for a,b in zip(kahler,fivebrane,strict=True))
    fx = Fraction(triple(line,kahler,kahler),9)
    rhs = Fraction(triple(line,line,line),9)+6-(Fraction(1,2)+lam)**2*36
    assert fx == rhs
    volume = Fraction(triple(kahler,kahler,kahler),9)
    visible_margin = volume-3*(-Fraction(8,3)*left-Fraction(5,3)*right-4*a3
                               +2*(left+right)-(Fraction(1,2)-lam)**2*weighted)
    hidden_margin = volume-3*(Fraction(triple(kahler,line,line),9)
                              +2*(left+right)-(Fraction(1,2)+lam)**2*weighted)
    return {"fivebrane_pairings": fivebrane, "chi_L_and_L2": index,
            "FI_witness_kahler": [str(a) for a in kahler], "FI_witness_lambda": str(lam),
            "FI_residual": str(fx-rhs), "FI_and_couplings_witness": (
                a3 > 0 and max(slope(d,kahler) for d in WALLS) < 0
                and visible_margin > 0 and hidden_margin > 0),
            "gauge_kinetic_margins": [str(visible_margin),str(hidden_margin)]}



def regular_times(multiplicity):
    return Counter(dict.fromkeys(CHARACTERS, multiplicity))


def leray_modules():
    """Derived line degrees. Character weights use inverse pullback on sections."""
    # P_i=beta_* W_i and R_i=R^1 beta_* W_i.
    p1 = [(-1, (1,0))]
    r1 = [(0, (0,0))]
    p2 = [(-1, (0,2)), (-2, (0,1))]
    r2 = [(1, (0,2)), (0, (0,1))]
    base_h1 = Counter()
    fibre_h1 = Counter()
    for (degree1, c1), (degree2, c2) in product(p1,p2):
        base_h1.update(p1_cohomology(degree1+degree2, add(c1,c2))[1])
    for left, right in ((p1,r2), (r1,p2)):
        for (degree1, c1), (degree2, c2) in product(left,right):
            fibre_h1.update(p1_cohomology(degree1+degree2, add(c1,c2))[0])
    # R^1 of the negative h-factors of V1,V2 are dual to the positive
    # pushdowns with a base O(-1). Both other elliptic factors give 3 O.
    families_v1 = regular_times(1)
    families_v2 = regular_times(2)
    return families_v1+families_v2, Counter(), base_h1, fibre_h1


def spinor_from_vector(triplet, hu):
    """Positive vector weights e_i split as (3 + 2) in the SU(5) frame."""
    vector = [triplet]*3 + [hu]*2
    y = [-2,-2,-2,3,3]
    bl = [-2,-2,-2,0,0]
    charge_to_field = {(1,1):"Q", (-4,-1):"u", (2,-1):"d",
                       (-3,-3):"L", (6,3):"e", (0,3):"N"}
    spinor = {}
    weights = set()
    for size in (0,2,4):
        for selected in combinations(range(5),size):
            twice_spin = [1 if i in selected else -1 for i in range(5)]
            field_charge = tuple(sum(s*q for s,q in zip(twice_spin,charge,strict=True))//2
                                 for charge in (y,bl))
            field = charge_to_field[field_charge]
            character = tuple(2*sum(s*c[axis] for s,c in zip(twice_spin,vector,strict=True)) % 3
                              for axis in (0,1))
            previous = spinor.setdefault(field,character)
            assert previous == character
            weights.add(tuple(twice_spin))
    assert len(weights) == 16
    return spinor


def vector_from_spinor(spinor):
    hu = inverse(add(spinor["Q"],spinor["u"]))
    triplet = inverse(add(spinor["Q"],spinor["Q"]))
    assert spinor_from_vector(triplet,hu) == spinor
    return {"Hu": hu, "Hd": inverse(hu), "T": triplet, "Tbar": inverse(triplet)}


def project_case(visible, dual, wedge, spinor, vector):
    result = {
        "family": project(visible,spinor),
        "conjugate": project(dual,{field:inverse(c) for field,c in spinor.items()}),
        "vector": project(wedge,vector),
    }
    # D5 roots +/- e_i +/- e_j and rank-five Cartan.
    positive = [vector["T"]]*3+[vector["Hu"]]*2
    roots = sum(add(c1 if i == 1 else inverse(c1), c2 if j == 1 else inverse(c2)) == (0,0)
                for (c1,c2),(i,j) in product(combinations(positive,2),product((-1,1),repeat=2)))
    return {"spinor_characters": {k:list(v) for k,v in spinor.items()},
            "vector_characters": {k:list(v) for k,v in vector.items()},
            "unique_common_spin_lift": spinor_from_vector(vector["T"],vector["Hu"]) == spinor,
            "unbroken_root_spaces": roots, "unbroken_algebra_dimension": 5+roots,
            "projected": result}


def charge_audit():
    # y is 6*Y in SM normalization and x is 3(B-L).
    y = dict(Q=1,u=-4,d=2,L=-3,e=6,N=0,Hu=3,Hd=-3)
    x = dict(Q=1,u=-1,d=-1,L=-3,e=3,N=3,Hu=0,Hd=0)
    reps = dict(Q=(3,2),u=(3,1),d=(3,1),L=(1,2),e=(1,1),N=(1,1),Hu=(1,2),Hd=(1,2))
    monomials = dict(LQd=("L","Q","d"), LLe=("L","L","e"), udd=("u","d","d"),
                     LHu=("L","Hu"), QQQL=("Q","Q","Q","L"), uude=("u","u","d","e"),
                     Nudd=("N","u","d","d"))
    charges = {name: [sum(table[f] for f in fields) for table in (y,x)]
               for name,fields in monomials.items()}
    anomaly = {f"Y^{a}X^{b}": sum(n*m*y[field]**a*x[field]**b
                                        for field,(n,m) in reps.items())
               for a,b in ((1,0),(0,1),(3,0),(2,1),(1,2),(0,3))}
    for label, table in (("Y",y),("X",x)):
        anomaly[f"SU3^2{label}"] = sum(m*table[f] for f,(n,m) in reps.items() if n == 3)
        anomaly[f"SU2^2{label}"] = sum(n*table[f] for f,(n,m) in reps.items() if m == 2)
    return {
        "operators_y6_and_x3": charges, "sneutrino_x3": x["N"],
        "residual_character_classes": {name: c[1] % x["N"] for name,c in charges.items()},
        "above_scale_X_forbids": [f for f in ("LQd","LLe","udd","LHu") if charges[f][1] != 0],
        "single_spurion_dressing_powers": {f: -charges[f][1]//x["N"] for f in ("LQd","LLe","udd","LHu")},
        "anomalies_one_family_plus_vectorlike_higgs_Dynkin2": anomaly,
        "tier_A": classify(*(charges[f][1] % x["N"] != 0 for f in ("LQd","LLe","udd")), stop=True),
    }


def listed(module):
    return [module[c] for c in CHARACTERS]


def extension_and_end_blocks():
    """Compute Ext degrees and traces of the two surface endomorphism blocks."""
    # Nonzero connecting map from the three-dimensional irreducible space.
    # Three O(1), O(-1) pairs become two O each in the B1 pushdown.
    positive_w1 = [-1]*3+[0]*9
    positive_w2 = [-1]*6+[0]*6
    ext_totals = [0,0]
    for first,second in product(positive_w1,positive_w2):
        cohomology = p1_cohomology(-1-first+second)
        for index,module in enumerate(cohomology):
            ext_totals[index] += module.total()
    assert all(count % 9 == 0 for count in ext_totals)
    invariant_ext = ext_totals[0]//9
    # Each nontrivial fixed surface locus has three points with denominator 3.
    # W1 quadratic trace there is 1. On B2 it is 4 when the two fibre
    # characters coincide, and 1 otherwise. H^0 is trivial, H^2 vanishes.
    traces_w2 = {(0,0):4*6-3}
    for a,b in CHARACTERS[1:]:
        fixed_trace = 4 if a == 0 or b == 2*a % 3 else 1
        traces_w2[a,b] = 1-fixed_trace
    dual_counts = []
    for u,v in CHARACTERS:
        by_phase = [sum(trace for (a,b),trace in traces_w2.items()
                        if (a*u+b*v) % 3 == phase) for phase in range(3)]
        assert by_phase[1] == by_phase[2]
        assert (by_phase[0]-by_phase[1]) % 9 == 0
        dual_counts.append((by_phase[0]-by_phase[1])//9)
    extension_directions = [invariant_ext-1]+[invariant_ext]*8
    w1_end = [(4*3-3)//9]*9
    opposite_ext = [ext_totals[1]//9]*9
    end_upper = [sum(terms) for terms in zip(extension_directions,w1_end,dual_counts,
                                             opposite_ext,strict=True)]
    return {
        "W1_plus_2h_degrees": positive_w1, "W2_plus_2h_degrees": positive_w2,
        "W1_pushdown_connecting_rank": 3,
        "Ext1_V2_V1": [invariant_ext]*9,
        "Ext1_V1_V2": opposite_ext,
        "H1_End_V1": w1_end, "H1_End_V2": dual_counts,
        "H1_EndV_extension_direction_lower_bounds": extension_directions,
        "H1_EndV_filtered_upper_bounds": end_upper,
    }


def bundle_audit():
    visible,dual,base_h1,fibre_h1 = leray_modules()
    wedge = base_h1+fibre_h1
    repaired_vector = vector_from_spinor(FAMILY)
    repaired_spinor = spinor_from_vector(VECTOR["T"],VECTOR["Hu"])
    # Canonical Ovrut–Purves–Spinner: align the base character axes so
    # the doublet direction is chi2. Spinor weights determine all phases.
    canon = {"Hu":(0,1), "Hd":(0,2), "T":(1,0), "Tbar":(2,0)}
    return {
        "character_order": [list(c) for c in CHARACTERS],
        "H1_V": listed(visible), "H1_V_dual": listed(dual),
        "H1_wedge2_V": listed(wedge), "H1_wedge2_from_base": listed(base_h1),
        "H1_wedge2_from_fibre": listed(fibre_h1), "H1_EndV": None,
        **extension_and_end_blocks(),
        "original_componentwise_projection": spectrum(visible,dual,wedge),
        "wilson_cases": {
            "literal": project_case(visible,dual,wedge,FAMILY,VECTOR),
            "spinor_retained": project_case(visible,dual,wedge,FAMILY,repaired_vector),
            "vector_retained": project_case(visible,dual,wedge,repaired_spinor,VECTOR),
            "canonical_axis_control": project_case(visible,dual,wedge,
                                                    spinor_from_vector(canon["T"],canon["Hu"]),canon),
        },
    }
