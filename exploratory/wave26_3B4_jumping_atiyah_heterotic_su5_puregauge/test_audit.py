from audit import (A, EXTENSION, P, equal_class_rank_three, geometry, jump,
                   line_matter, multiply, published_su5, run)


def test_smooth_support_and_freeness():
    data = geometry()
    assert data["h11"] == 2
    assert len(data["square_minors"]) == 19
    assert all(data["square_minors"])
    assert A.det() == 104 and data["cube_row_sum"] == 8


def test_atiyah_rational_rank_and_full_endomorphism_witness():
    data = jump()
    assert data["h21"] == 11
    assert data["invariant_koszul_shape"] == [31, 31]
    assert data["invariant_koszul_rank"] == 27
    assert data["augmented_rank"] == 28
    assert data["full_atiyah_rank"] == 1
    assert len(data["reverse_weight_blocks"]) == 3
    assert all(b["rank"] == b["source"] == 3 for b in data["reverse_weight_blocks"])
    assert not multiply(EXTENSION, P, 0)


def test_integral_source_is_sum_of_curve_classes():
    data = geometry()
    c = data["bianchi_integral_pairings"]
    assert c["five_brane"] == tuple(map(sum, zip(*data["effective_curve_pairings"])))
    assert c["tangent"] == tuple(map(sum, zip(c["five_brane"], c["flat"], c["extension"])))


def test_hidden_roles():
    data = line_matter()
    assert data["line_h1"] == [1, 1]
    assert data["e7_multiplets_56"] == 2
    assert data["flat_e8_charged_multiplets"] == 0
    assert data["flat_e8_pure_sym_b0"] == 90


def test_published_su5_equivariance():
    data = published_su5()
    assert data["parity_ranks"] == [9, 7]
    assert data["wedge2_dual_h1_even_odd"] == [3, 4]
    assert data["wedge2_h1_even_odd"] == [0, 1]
    assert (data["families"], data["higgs_pairs"], data["extra_triplets"]) == (3, 1, 0)


def test_verdict_does_not_borrow_spectrum_across_geometries():
    result = run()
    assert result["verdict"] == "SCOPED_OBSTRUCTION"
    assert result["link_4_granted"] is False
    assert result["fabricated_proxy_spectrum_used"] is False
    assert result["pinned_pair"]["physical_hessian"] is None
    assert result["pinned_pair"]["grades"]["equivariant_higgs_pair"] == "open"



def test_twisted_rank_five_chirality_obstruction():
    result = equal_class_rank_three()
    assert result["cover_candidate_weights"] == [(-2, -1), (-1, -2), (1, 2), (2, 1)]
    assert result["descendable_candidate_weights"] == []
