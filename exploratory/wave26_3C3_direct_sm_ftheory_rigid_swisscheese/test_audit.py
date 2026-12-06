from fractions import Fraction
import json
from pathlib import Path

import pytest

from audit import anomaly_sums, results
from geometry import bases
from matter_parity import ROWS, coefficient_lifts


@pytest.fixture(scope="module")
def geometries():
    return bases()


@pytest.fixture(scope="module")
def audit_data():
    return results()


@pytest.mark.parametrize("index,cube,chern,picard", [
    (0,64,[6],1), (1,56,[6,0],2), (2,48,[6,0,0],3),
    (3,40,[6,0,0,0],4), (4,46,[7,1,1,0],4),
])
def test_toric_ring_and_mori(geometries, index, cube, chern, picard):
    base = geometries[index]
    row = base.describe()
    assert row["picard"] == picard
    assert row["c1_cubed"] == cube
    assert row["c1_c2"] == 24
    assert row["c2_pairings"] == chern
    assert row["weak_fano"]
    assert row["fano"] == (index in (0,1,4))
    assert row["exceptional"] or index == 0
    assert all(item["vertical_index"] == 1 for item in row["exceptional"])


def test_mori_wall_witnesses(geometries):
    for base in geometries[2:]:
        for top, rows in ROWS.items():
            for degrees in rows:
                lifts, walls = coefficient_lifts(base, top, degrees)
                assert not lifts
                assert walls
                for wall in walls:
                    assert 2*base.degree(base.k,wall) - (degrees[0]+degrees[1])*wall[0] < 0


def test_one_point_lift_is_unique_in_each_presentation(geometries):
    base = geometries[1]
    for top, rows in ROWS.items():
        accepted = [(r, lifts) for r in rows if (lifts := coefficient_lifts(base,top,r)[0])]
        assert len(accepted) == len(accepted[0][1]) == 1
        assert accepted[0][0] == rows[3]
        _, _, s, v, coefficients = accepted[0][1][0]
        assert s.coeff(base.basis[1]) == -2
        assert v.coeff(base.basis[1]) == -(1 if top == 31 else 3)
        assert all(base.nef(D) for D in coefficients)


def test_signed_anomaly_traces():
    sums = anomaly_sums()
    assert sums["continuous"] == [0]*5
    assert sums["su2_mod2_count"] == 12
    assert sums["odd_mixed_su3_su2"] == [12,12]
    assert sums["odd_mixed_abelian_charge_sums"] == [360,0]


def test_f11_integer_tadpole_fails(audit_data):
    assert [Fraction(base["F11"]["d3"]) for base in audit_data["bases"][1:]] == [
        Fraction(5219,112), Fraction(1329,32), Fraction(583,16), Fraction(926,23),
    ]
    assert all(not base["F11"]["gates"]["positive_integer_d3"] for base in audit_data["bases"][1:])
    assert all(not candidate["visible_disjoint"]
               for base in audit_data["bases"] for candidate in base["F11"]["m5"])


def test_parity_controls_recover_prior_d3_and_euler(audit_data):
    lifts = [lift for row in audit_data["bases"][0]["paired_tops"] for lift in row["lifts"]]
    assert len(lifts) == 10
    assert [int(x["d3"]) for x in lifts] == [33,43,38,44,39]*2
    assert [x["euler_fourfold"] for x in lifts] == [864,1056,942,1086,966]*2
    assert all(x["wu_shift"] and x["integral_necessary"] for x in lifts)


def test_lifted_flux_fails_tadpole_wu_and_lattice_checks(audit_data):
    candidates = [lift for row in audit_data["bases"][1]["paired_tops"] for lift in row["lifts"]]
    assert len(candidates) == 2
    for entry, target in zip(candidates, [[-3,0,3,0,3,0,-3,3,0],[0,3,3,0,-3,0,3,3,0]], strict=True):
        assert entry["indices"] == target
        assert entry["c1_zero"] and entry["chi_o_fourfold"] == "2"
        assert entry["chirality_and_fi_equations_verified"]
        assert entry["euler_fourfold"] == 846
        assert entry["flux_norm"] == "1979/790"
        assert entry["d3"] == "13429/395"
        assert entry["integral_necessary"] and entry["wu_products"]
        assert not entry["wu_shift"] and entry["wu_difference"] == "-74258/395"
        assert entry["shift_denominator_in_product_lattice"] == 9480
        assert entry["vertical_product_discriminant"] == 8190720
        assert not entry["shift_order_square_divides_discriminant"]
        assert entry["shift_order_divides_discriminant"]
        assert entry["generic_fiber_component_flatness_prescreen"]
        assert entry["m5"]["E1"]["gauge_disjoint"]
        assert entry["m5"]["E1"]["restriction_rational_vertical_vanishes"]


def test_live_gate_withholds_link4_and_all_mass_spectra(audit_data):
    assert audit_data["graded_row_count"] == 44
    assert audit_data["verdict"] == "SCOPED_OBSTRUCTION"
    assert not audit_data["link4"]
    assert not audit_data["fabricated_proxy_spectrum_used"]
    for base in audit_data["bases"]:
        stabilization = base["stabilization"]
        assert stabilization["visible_flux_w0"] == "0"
        assert stabilization["conditional_truncated_axion_hessian_nullity_lower_bound"] == (2 if base["exceptional"] else 1)
        assert stabilization["full_real_mass_squared_hessian"] is None
        assert stabilization["d3_available_for_same_base_physical_flux"] is None
        assert stabilization["ads_or_ds_vacuum"] is None


def test_committed_evidence_matches_live_calculation(audit_data):
    encoded = json.loads((Path(__file__).with_name("results.json")).read_text())
    assert encoded == json.loads(json.dumps(audit_data, allow_nan=False))
