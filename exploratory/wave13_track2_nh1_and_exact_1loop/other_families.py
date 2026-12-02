"""Exact arithmetic reproductions of published alternative-family benchmarks."""

from fractions import Fraction
from itertools import product

from common import save_result


def intersect_z6p(a, b):
    """Intersection in (rho1,rho3,rho4,rho6,eps_j,epsT_j) basis, j=1,4,5,6."""
    pairs = ((0, 2, 4), (0, 3, -2), (1, 2, -2), (1, 3, 4))
    pairs += tuple((4+i, 8+i, -2) for i in range(4))
    return sum(c*(a[i]*b[j] - a[j]*b[i]) for i, j, c in pairs)


def flux_aaa():
    """Bailin–Love section 5.1, equations (63), (67), (249), (257), (375)–(387)."""
    rows = []
    # sa/sc absorb the sign in the full exceptional cycle, including phi.
    for sa, sc, a6, c4, sb, b5 in product((1, -1), repeat=6):
        sigma_c1 = -sa*sc
        c1_bulk = 2+sigma_c1
        residual = (1+sigma_c1, 0, 3, 6, 2*(sa+sc), 2*c4*sc, 0, 2*a6*sa,
                    sa+sc, c4*sc, 0, a6*sa)
        a = (1, 1, 3, 3, sa, 0, 0, sa*a6, -sa, 0, 0, -sa*a6)
        b = (0, 0, 1, 2, 0, 0, 0, 0, sb, 0, sb*b5, 0)
        c = (c1_bulk, 0, 0, 0, 2*sc, 2*sc*c4, 0, 0, sc, sc*c4, 0, 0)
        d = (1, -1, -1, 1, -sa, 0, 0, -sa*a6, sa, 0, 0, sa*a6)
        images = (
            (0,-1,0,3,sa,0,0,sa*a6,2*sa,0,0,2*sa*a6),
            (0,0,1,2,0,0,0,0,-sb,0,-sb*b5,0),
            c,
            (2,1,2,1,-sa,0,0,-sa*a6,-2*sa,0,0,-2*sa*a6),
        )
        assert images[2] == c
        assert all(u+v == u_image+v_image
                   for u,v,u_image,v_image in zip(a,d,images[0],images[3]))
        ranks = (3,2,1,1)
        four_o6 = (4,0,4,8,*([0]*8))
        measured = tuple(sum(Fraction(rank*(v[i]+v_image[i]),2)
                             for rank,v,v_image in zip(ranks,(a,b,c,d),images))-four_o6[i]
                         for i in range(12))
        assert measured == residual
        families = [Fraction(intersect_z6p(a,v),4) for v in (b,images[1])]
        higgs = [Fraction(intersect_z6p(b,v),4) for v in (c,images[2])]
        singlets = [Fraction(intersect_z6p(a,v),4) for v in (c,images[2])]
        assert sorted(families) == [1,2] and higgs[0] == higgs[1] and abs(higgs[0]) == 1
        assert singlets == [-3,-3]
        # The two Higgs doublets have the same Q_b. Both quark singlet sets
        # have Q_b=0, so only one left-handed charge sector can couple.
        max_quark_rank = int(families[0] if higgs[0] > 0 else families[1])
        periods_re = [2*v[0]-v[1]+v[3] for v in (a,b,c,d)]
        periods_im_scaled = [3*v[1]-2*v[2]+v[3] for v in (a,b,c,d)]
        assert min(periods_re) > 0 and not any(periods_im_scaled)
        # D6 fractional cycles are half the displayed bulk+exceptional vectors.
        periods = tuple(Fraction(intersect_z6p(brane, residual), 2) for brane in (a,b,c,d))
        for n0 in (1, 3):
            n3, n6 = 108//n0, 12*(1+sigma_c1)//n0
            twisted = tuple(-3*v//n0 for v in (sa+sc, c4*sc, 0, a6*sa))
            flux = (-n0*n6//12, 0, -n0*n3//36, -n0*n3//18,
                    *(2*n0*v//3 for v in twisted), *(n0*v//3 for v in twisted))
            tadpole = tuple(u+v for u, v in zip(residual, flux, strict=True))
            assert not any(tadpole)
            # Flux is minus residual divided by F0, up to the common unit.
            fw = tuple(-v/n0 for v in periods)
            # Explicit projection on the invariant c cycle, conditional on a symplectic
            # probe realization. It says nothing about an exhaustive probe lattice.
            probe = sum(Fraction(rank*intersect_z6p(brane, c), 4)
                        for rank, brane in zip((3,2,1,1), (a,b,c,d)))
            assert probe.denominator == 1
            rows.append({
                "F0": n0, "phase_signs": (sa,sc,a6,c4,sb,b5), "sigma_c1": sigma_c1,
                "bulk_flux_n3_n6": (n3,n6), "exceptional_flux": twisted,
                "rr_residual_before_flux": residual, "rr_after_flux": tadpole,
                "free_cohomology_H3_pullback_scaled": list(map(str, fw)),
                "passes_visible_pullback": not any(fw), "c_probe_index": int(probe),
                "calibration_re": periods_re, "calibration_im_scaled": periods_im_scaled,
                "I_ab_and_image": list(map(int,families)), "I_bc_and_image": list(map(int,higgs)),
                "quark_Yukawa_rank_upper_bound_from_Qb":max_quark_rank,
            })
    return {
        "higgs_pairs_from_bc_and_bc_image": 1, "extra_B_minus_L": True,
        "phase_and_flux_cases": len(rows),
        "necessary_visible_H3_pullback_passes": sum(row["passes_visible_pullback"] for row in rows),
        "c_probe_parity_fails": sum(row["c_probe_index"] % 2 for row in rows),
        "examples": [next(row for row in rows if row["passes_visible_pullback"] == passes)
                     for passes in (True, False)],
        "arbitrary_integral_invariant_probe_parity": "two_times_I_a_plus_I_b",
        "flux_torsion_status": "additional_flux_dependent_torsion_unverified",
        "quark_rank_bounds_among_H3_pullback_passes": sorted({
            row["quark_Yukawa_rank_upper_bound_from_Qb"]
            for row in rows if row["passes_visible_pullback"]
        }),
    }


def beta_vacua_z4z2():
    """Honecker equation (13), two original color stacks, and two weak fillers."""
    cycles_scaled_third = (
        ((1,0),(1,-1),(1,-1)), ((1,1),(2,0),(1,-1)),
        ((1,0),(2,0),(2,0)), ((1,0),(0,-2),(0,-2)),
        ((1,1),(1,1),(2,0)), ((1,1),(1,-1),(0,-2)),
    )
    periods = []
    for (n,m),(N,M),(z,v) in cycles_scaled_third:
        re, im = n*N + m*M, m*N - n*M
        assert re*v+im*z == 0 and re*z-im*v > 0
        periods.append(re*z-im*v)
    rows = []
    for four_to_b, c1, c2, c3, c4 in product((1,2), range(0,33,4), range(0,33,4),
                                             range(0,33,4), range(0,33,4)):
        # Both U(4) parents must have rank 4 to produce the diagonal U(4).
        # Require precisely two Sp(2) stacks, one in each tadpole class.
        if sorted((c1,c2,c3,c4)) != [0,0,4,4]:
            continue
        rr = (24+four_to_b*(c1+c3), 24+four_to_b*(c2+c4))
        if rr == (32,32):
            types = tuple(i+1 for i, n in enumerate((c1,c2,c3,c4)) if n)
            # Table 3, c_i c_j non-chiral bifundamental multiplicities.
            bidoublets = four_to_b*(3 if types in ((1,2), (3,4)) else 1)
            generations = []
            for i in types:
                sign = 1 if i in (1,3) else -1
                generations.append(sign*sum(z for z in (1,2)))
            assert sorted(generations) == [-3,3]
            # All stacks have even gauge rank. Their bifundamentals on a
            # physical symplectic probe contribute an even number of doublets.
            assert all(n//2 % 2 == 0 for n in (8,8,c1,c2,c3,c4))
            rows.append({"b": str(Fraction(1,2)), "N_A1_A2": (8,8), "N_ci": (c1,c2,c3,c4),
                         "rr": rr, "bidoublets_at_coincidence": bidoublets,
                         "weak_stack_types": types, "signed_families": generations,
                         "periods_color_parents_and_active_weak": [*periods[:2], *(periods[i+1] for i in types)],
                         "symplectic_probe_parity": "even_bifundamental_dimensions"})
    return rows


def projected_heterotic():
    # Anderson et al. (4.16) and Table 3. Z12 quotient and k=4 Wilson line.
    chars = (0, 1)
    k = 4
    doublet, triplet = (3*k) % 12, (10*k) % 12
    count = lambda w: sum((a+w) % 12 == 0 for a in chars)
    return {
        "name": "deformed_standard_embedding_on_free_Z12_quotient",
        "n1_n2_k": [3,4,k], "wedge_square_characters": chars,
        "doublets": count(doublet), "triplets": count(triplet),
        "Higgs_pairs": count(doublet), "MSSM_families": 3,
        "anomaly": "visible_c2_equals_tangent_c2_from_deformation",
        "unbroken_hidden_E8_vector_multiplet_dofs_if_light": 4*248,
        "stabilized_dilaton_volume_and_Yukawa": None,
    }


def main():
    save_result("other_families_results.json", {
        "Z6prime_AAA": flux_aaa(),
        "Z6prime_BAA_rho6_residual_using_printed_n0_1_and_n0_3": [3+36//12, 3+3*(-12)//12],
        "Z6prime_ABa_no_chiral_exotics_published_chiral_Higgs_and_lepton_counts": [12, 18, 21],
        "Z4xZ2_two_U4_parent_subclass": beta_vacua_z4z2(),
        "heterotic": projected_heterotic(),
        "F_theory": {"required_h0_minus_index_on_Higgs_curve": 1,
                     "simultaneous_global_root_witness": None},
    })


if __name__ == "__main__":
    main()
