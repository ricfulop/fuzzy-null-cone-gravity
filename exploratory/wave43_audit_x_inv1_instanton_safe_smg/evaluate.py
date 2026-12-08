"""Map independent measurements to the frozen decision criteria."""
from custody import archived
from verdict import GATE


def invariant(result):
    return (all(x==0 for g in ("colour_offdiagonal_nonzero_terms","weak_offdiagonal_nonzero_terms")
                for x in result[g].values())
            and all(r==g==b and spin==0 for r,g,b,spin in result["Cartan_weights"]))


def score(custody,live,a,b):
    tol = GATE["tolerances"]
    w42a = archived("mechanism_1a")
    w42b = archived("mechanism_1b")
    r = a["spectra"]
    w = b["widths"]
    data = w42b["designs"]["stabilized"]
    drivers = ("scipy_default","numpy")
    exact_a = (a["minimal_degrees"] == [6,12] and a["t_monomials"]==576
               and all(invariant(x) for x in [a["dodecic"],a["sextic"],*a["quartics"]])
               and a["dodecic"]["charges_Y6_B3_L"]==[[0,9,3]]
               and a["sextic"]["charges_Y6_B3_L"]==[[0,-3,-3]]
               and {k:x["monomials"] for k,x in a["proton"].items()}=={"QQQL":48,"uude":9}
               and all(x["projected_zero_in_both_directions"] for x in a["proton"].values())
               and all(x["negative_index"]==0 for x in a["local_norm_squares"].values())
               and a["norm_upper_squared"]==1344**2*6<=3300**2
               and a["quark_certificate"]["negative_inertias"]==[1,1]
               and a["quark_certificate"]["ground_in_sector"]
               and a["bilinears"]=={"checked":2256,"sector_preserving":0})
    spectrum_a = (a["sector_dimension"]==518010 and [x["kappa"] for x in r]==[0,0.25,0.5,0.75]
                  and abs(r[0]["T"])<1e-10 and r[0]["HL_norm"]<1e-10
                  and all(abs(x["E0"]-y["ground_energy"])<=tol["spectrum_abs"]
                          and abs(x["sector_gap"]-y["sector_gap"])<=tol["spectrum_abs"]
                          and max(x["ground_residual"],x["excited_residual"])<=1e-8
                          and x["max_centered_density"]<=1e-10 for x,y in zip(r,w42a["spectra"]))
                  and all(abs(x["T"])>1e-6 and x["HL_norm"]>1e-6 and x["H_B_norm"]>1e-6 for x in r[1:]))
    spectrum_b = ([x["dimension"] for x in w]==[480,2208,7936,24960]
                  and all(not x["exact_skew_nnz"] and x["gauss_transition_checks"]>0
                          and x["loop_number_commutator_entry"]>0 and x["ground_full_residual"]<=1e-8
                          and x["neutral_gap"]>=0.5 and abs(x["neutral_gap"]-y["neutral_gap"])<=tol["spectrum_abs"]
                          and x["min_transfer_eigenvalue"]>=0.112 and x["charged_threshold"]>=0.1
                          and abs(x["charged_threshold"]-y["charged"]["threshold"])<=tol["spectrum_abs"]
                          and x["pure_gauge_gap"]>=1.04 for x,y in zip(w,data))
                  and b["analytic_pure_gauge_floor"]=="26/25" and b["gap_ratio_w5_w4"]>=0.95
                  and all(x["left_occupation"]>y["left_occupation"] for x,y in zip(w,w[1:]))
                  and abs(w[-1]["left_occupation"]/data[-1]["left_chiral_occupation"]-1)
                  <=tol["occupation_relative_at_w5"])
    unitary_b = all(
        not row["exact_skew_nnz"]
        and row["full_block_maxima"][driver]["relative_eigenpair_backward_fro"]<=tol["lapack_backward_normalized"]
        and row["full_block_maxima"][driver]["gram_identity_entry"]<=tol["gram_identity_entry"]
        and max(row["largest_unitarity_error_blocks"][driver]["expm"][key]
                for key in ("roundtrip_entry","gram_entry"))<=tol["expm_unitarity_entry"]
        for row in w for driver in drivers
    )
    # The first-sweep recorded values still count even on a library with better orthogonality.
    historical_pass = all(x["unitarity_entry_max"]<=tol["lapack_entry_gate"]
                          for x in w42b["mrrr_solver_diagnostic"])
    first_sweep = historical_pass and all(x["full_block_maxima"]["scipy_default"]["unitarity_entry"]
                                          <=tol["lapack_entry_gate"] for x in w)
    # The two fixed-L trial states yield E1 <= E0(H0)+1 for either sign.
    # Weyl for E0 then strictly contradicts the advertised 1-kappa bound at negative kappa.
    signed_bound_counterexample = (a["trial_subspace_L"]==[0,1]
                                   and a["norm_upper_squared"] < 3293**2 < 3300**2)
    return {"custody_integrity":custody["pass"],"live_replay":live["pass"],
            "mechanism_1a_exact":exact_a,"mechanism_1a_spectrum":spectrum_a,
            "mechanism_1b_spectrum":spectrum_b,"mechanism_1b_unitary":unitary_b,
            "first_sweep_gate":first_sweep,"claims_need_no_correction":not signed_bound_counterexample}
