from fractions import Fraction
from itertools import product
from math import lcm

import mpmath as mp

from calculations import character_order, evaluate, spin_system
from crosscheck import replay


def test_independent_replay():
    result = evaluate()
    independent = replay()
    geo = result["geometry"]
    assert independent["local_import_count"] == 0
    quantities = (
        (geo["ball_floor_unit_curvature"], independent["ball"]),
        (geo["retained_core_half_volume_floor"], independent["core"]),
        (geo["ball_at_r5"]["weyl_ceiling_gev"], independent["ball_weyl"]),
        (geo["core_at_r5"]["weyl_ceiling_gev"], independent["core_weyl"]),
        (result["bbn"]["gravity_only_gravitino_mass_gev"], independent["gravity_only_gravitino_mass_gev"]),
    )
    assert all(mp.almosteq(x, y, rel_eps=mp.mpf("1e-50")) for x, y in quantities)
    assert result["selection"]["w40_with_free_meson_phase"] == independent["w40_orders"]
    assert result["selection"]["nonunimodular_non_r"] == independent["ordinary_neutral_yukawa_orders"]
    assert result["selection"]["nonunimodular_with_unit_yukawa"] == independent["ordinary_unit_yukawa_orders"]
    for name, (count, witness) in result["spin"].items():
        valid = independent["spin_witnesses"][name]
        assert count == len(valid)
        assert witness in valid if valid else witness is None


def test_rank_two_orders_against_fraction_enumeration():
    for a, b, c, d in product(range(-1, 3), repeat=4):
        denominator = abs(a*d - b*c)
        if denominator == 0:
            continue
        # The first two rows impose that both coordinates have denominator
        # dividing their determinant, by direct inversion.
        for row in ((0, 0), (2, -1), (-1, 1)):
            rows = [(a, b), (c, d), row]
            shifts = []
            for i, j in product(range(denominator), repeat=2):
                point = (Fraction(i, denominator), Fraction(j, denominator))
                if all((p*point[0] + q*point[1]) % 1 == 0 for p, q in rows):
                    shifts.append(point)
            for p, q in ((1, 0), (0, 1), (1, -1), (3, 3)):
                denominators = [((p*x + q*y) % 1).denominator for x, y in shifts]
                assert character_order(rows, (p, q)) == lcm(*denominators)


def test_rank_deficient_characters():
    assert character_order([(6, -9), (-4, 6)], (2, -3)) == 1
    assert character_order([(8, 12), (4, 6)], (2, 3)) == 2
    assert character_order([(0, 0), (4, 6)], (1, 0)) is None
    assert character_order([], (1, 0)) is None
    assert character_order([], (0, 0)) == 1


def test_elimination_against_direct_spin_enumeration():
    for masks in product(range(8), repeat=3):
        for bits in product(range(2), repeat=3):
            rows = list(zip(masks, bits))
            expected = [x for x in range(8) if all(
                (row & x).bit_count() % 2 == bit for row, bit in rows
            )]
            count, witness = spin_system(3, rows)
            assert count == len(expected)
            assert witness in expected if expected else witness is None


def test_new_and_old_geometry_inferences():
    result = evaluate()
    geo = result["geometry"]
    ball = geo["ball_at_r5"]
    core = geo["core_at_r5"]
    assert ball["weyl_gut_volume_threshold"] < geo["embedded_ball_half_volume_floor"]
    assert geo["embedded_ball_half_volume_floor"] < ball["weyl_ew_volume_threshold"]
    assert core["weyl_ew_volume_threshold"] < geo["retained_core_half_volume_floor"]
    assert mp.mpf("1e-35") < core["legacy_gut_vw_ceiling"]
    assert geo["r5_benchmark_legacy_kk_gev"] > core["lee_single_alpha_1_gev"]
    assert result["bbn"]["gravity_only_gravitino_mass_gev"] < 2770000
