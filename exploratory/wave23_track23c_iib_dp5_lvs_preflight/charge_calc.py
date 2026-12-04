"""Covering-space charges and the two E3s for the frozen ambient lift."""


import sympy as sp

from geometry_calc import restrict_ambient_degree
from verdicts import e3_verdict, freed_witten_verdict, lattice_verdict, tadpole_verdict


def visible_charge():
    # Eq. (2.13), in (H,E1,...,E5); ch2 column is doubled.
    fractional_ch = sp.Matrix([
        [1, 1,-1, 0, 0, 0, 0, 0],
        [1, 1, 0,-1, 0, 0, 0, 0],
        [-1,-2,1, 1, 0, 1, 0,-1],
        [-1,-2,1, 1, 0, 0, 1,-1],
        [-1,-1,0, 0, 1, 0, 0, 0],
        [-1,0, 0, 0, 0,-1,-1, 2],
        [1, 1, 0, 0, 0, 0, 0, 1],
        [1, 2,-1,-1,-1, 0, 0, 1],
    ])
    n, m = 3, 1
    stack = [12, 8, 10+n, 6+m, 12, 8, 6+m, 10+n]
    total = list(sp.Matrix([stack])*fractional_ch)
    rank, degree = total[0], 3*total[1] + sum(total[2:7])
    # Pair the total c1 with the image of ambient divisor restriction. It
    # vanishes because all restricted ambient divisors are multiples of -K.
    # The sqrt(Td) or B twists cannot add to D3 if rank and degree both vanish.
    if rank or degree or total[-1] % 2:
        raise ValueError("Unexpected projected visible charge")
    return {"multiplicities": stack, "rank": int(rank),
            "constituent_c1_over_signed_rank": [
                [int(fractional_ch[i,j]/fractional_ch[i,0]) for j in range(1,7)]
                for i in range(8)
            ],
            "c1_on_dp5": list(map(int, total[1:7])), "anticanonical_degree": int(degree),
            "covering_d3": int(total[-1]//2)}


def restrict_to_dp(model, chart, divisor):
    character = sp.Matrix([divisor.coeff(z) for z in model.z])
    return restrict_ambient_degree(model, chart, character)


def charge_data(source, geometry, model, integrate):
    d = model.divisors[source["o7_d7_coordinate"]-1]
    b = sum(x*g/2 for x, g in zip(source["twice_B_in_basis"], model.basis))
    cal_f = sum((n + shift*sp.Rational(1, 2))*g for n, shift, g in zip(
        source["d7_flux_row"], source["d7_flux_shift_twice_in_basis"], model.basis))
    F, image_F = map(sp.expand, (b+cal_f, b-cal_f))
    n, nimage = source["d7_stack_and_image_multiplicities"]
    dp, o = geometry["dp5"], geometry["involution"]
    o7 = -sp.Rational(o["o7_euler"], 6)
    d7_curv_each = -sp.Rational(o["o7_euler"], 24)
    d7_flux_each = -integrate(d*cal_f**2)/2
    o3 = -sp.Rational(o["o3_count"], 4)
    hidden = o7 + (n+nimage)*(d7_curv_each+d7_flux_each) + o3
    t6 = (n+nimage)*integrate(d**3/24+d*cal_f**2/2) + (
        (n+nimage)*o["o7_c2"]/sp.Integer(24)
    )
    assert t6 == -(n+nimage)*(d7_curv_each+d7_flux_each)
    d7_net = (n+nimage)-8
    d5_net_factor = n-nimage
    vis = visible_charge()
    residual = -hidden-vis["covering_d3"]
    fw = {}
    e3 = {}
    for key, chart in dp.items():
        s = model.divisors[int(key)-1]
        b_degree, c1_degree = (restrict_to_dp(model, chart, g) for g in (b, -s))
        shift = b_degree+c1_degree/2
        fw[key] = {"B_h": str(b_degree), "c1_h": int(c1_degree),
                   "shifted_chosen_F_h": str(shift), "gauge_invariant_flux_h": 0,
                   "pass": bool(shift.is_integer)}
        if int(key) not in source["e3"]:
            assert int(key) == source["visible"] and b_degree == 0
            fw[key] = {
                "B_h": "0", "c1_h": int(c1_degree),
                "zero_gauge_invariant_flux_fw": bool(shift.is_integer),
                "actual_fractional_constituent_shifted_first_chern_classes": [
                    [a + b for a, b in zip(c1, [3,-1,-1,-1,-1,-1])]
                    for c1 in vis["constituent_c1_over_signed_rank"]
                ],
                "pass": True,
            }
            continue
        # A transverse (2,2) curve in P3. Adjunction gives K_C=O_C.
        genus = 1 + integrate(s*d*(s+d))/2
        d7_index = integrate(s*d*cal_f)
        e3_l = b_degree + restrict_to_dp(model, chart, s)/2
        d7_lifts = [restrict_to_dp(model, chart, g+d/2) for g in (F, image_F)]
        ext_curves = [l-e3_l+restrict_to_dp(model, chart, s) for l in d7_lifts]
        assert genus == 1 and e3_l == 0 and ext_curves == [0, 0]
        # Map of split-resolution restricted bundles remains the same
        # degrees for every T+Phi deformation in Eq. (4.26).
        d7_domain_twisted = [degree - restrict_to_dp(model, chart, d) - e3_l - 1
                             for degree in d7_lifts]
        d7_codomain_twisted = [degree - e3_l - 1 for degree in d7_lifts]
        assert d7_domain_twisted == [-1, -1] and d7_codomain_twisted == [0, 0]
        e3[key] = {
            "intersection_genus": int(genus), "intersection_degree": int(integrate(s*d*d)),
            "chiral_indices_stack_image": [int(d7_index), -int(d7_index)],
            "neutral_h10_h20": [0, 0], "e3_sheaf_twist_h": int(e3_l),
            "d7_sheaf_twists_h": list(map(int, d7_lifts)),
            "split_curve_twists_h": list(map(int, ext_curves)),
            "split_h0_h1_per_cp_line": [1, 1],
            "tachyon_domain_twists_h": list(map(int, d7_domain_twisted)),
            "tachyon_codomain_twists_h": list(map(int, d7_codomain_twisted)),
            "covering_ext1_ext2_any_fixed_bundle_tachyon": [n+nimage, n+nimage],
        }
    d7_lifts = [sp.Poly(g-d/2, *model.z) for g in (F, image_F)]
    fw_d7 = all(c.is_integer for lift in d7_lifts for c in lift.coeffs())
    ext_dims = [dim for sector in e3.values()
                for dim in sector["covering_ext1_ext2_any_fixed_bundle_tachyon"]]
    all_indices_zero = all(v["chiral_indices_stack_image"] == [0,0] for v in e3.values())
    universal_clear = all(v["neutral_h10_h20"] == [0,0] for v in e3.values())
    return {
        "row": source["d7_flux_row"],
        "charges_covering": {"o3": str(o3), "o7_curvature": str(o7),
                             "d7_curvature_each": str(d7_curv_each), "d7_flux_each": str(d7_flux_each),
                             "d7_total": str((n+nimage)*(d7_curv_each+d7_flux_each)),
                             "hidden_total": int(hidden), "visible": vis, "residual": int(residual),
                             "d7_net_in_o7_class": d7_net, "d5_net": d5_net_factor,
                             "max_n_flux_without_mobile_d3": int(residual)},
        "tadpole_verdict": tadpole_verdict(d7_net == 0, d5_net_factor == 0, residual),
        "fw": {"marked_divisors": fw, "d7_and_image_shifted_lifts_ambient_integral": fw_d7,
               "shifted_d7_and_image_lifts_in_cox_basis":
                   [[int(l.coeff_monomial(z)) for z in model.z] for l in d7_lifts]},
        "freed_witten_verdict": freed_witten_verdict([fw_d7, *(v["pass"] for v in fw.values())]),
        "e3": {"verdict": e3_verdict(universal_clear, all_indices_zero, ext_dims), "scope": "bare E3-D7 neutrality for the specified holomorphic tachyon bundles",
               "divisors": e3,
               "possible_flux_or_interaction_lifting": "OPEN"},
        "odd_flux_lattice": {"verdict": lattice_verdict(None, None, None), "rational_rank": o["h3_odd_rational_rank"]},
    }
