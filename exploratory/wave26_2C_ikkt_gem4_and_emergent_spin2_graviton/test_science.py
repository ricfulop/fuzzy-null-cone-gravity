import json
from fractions import Fraction
from pathlib import Path

from gem import ANSAETZE
from gem_audit import independent_boson_control
from gravity import compact_trace_over_pi2, run as gravity_run
from planar import diagrams, fermion_configurations, polynomial
from verdict import grade

ROOT = Path(__file__).resolve().parent


def strict_read(name):
    def reject(token):
        raise ValueError(token)
    return json.loads((ROOT / name).read_text(), parse_constant=reject)


def test_pair_compression_labelled_multiplicities():
    for n in range(0, 9, 2):
        count = sum(w for _, w in fermion_configurations(range(0, 3*n, 3)))
        expected = 1
        for i in range(1, 2*n, 2):
            expected *= i
        assert count == expected


def test_labelled_small_order():
    chart = ANSAETZE[0]
    axes = tuple(i for i, n in enumerate(chart.groups) for _ in range(n))
    for order in (1, 2, 3):
        assert polynomial(order, axes, chart.form) == polynomial(
            order, axes, chart.form, labelled=True
        )


def test_xy_commutator_independent_moments():
    assert [independent_boson_control(i) for i in range(1, 4)] == [1, Fraction(-7, 2), 23]
    raw = strict_read("gem_results.json")
    assert raw["validations"]["independent_two_flavor_order4_coefficient"] == str(
        independent_boson_control(4)
    )


def test_numeric_evidence_is_not_a_full_pass():
    gem = strict_read("gem_results.json")
    assert len(gem["by_dimension"]) == 6
    assert len(gem["roots"]) == 2*len(ANSAETZE)
    assert float(gem["max_pms_residual"]) < 1e-25
    result = strict_read("result.json")
    assert grade(result["evidence"])["verdict"] == result["verdict"] == "GEM-ONLY"
    assert result["link2_full_pass_granted"] is False
    assert len(diagrams(2)[1]) == 3


def test_rigid_background_scope():
    gravity = gravity_run()
    assert strict_read("gravity_results.json") == gravity
    assert gravity["compact_adjoint_laplacian_over_mK_squared"] == [0, 2, 2, 2]
    assert compact_trace_over_pi2(3, Fraction(3, 100)) == Fraction(203316843, 17479924)
    assert gravity["fierz_pauli_control"]["tt_quotient_dim"] == 2
    assert gravity["full_sourced_tt_residues"] is None
    assert gravity["physical_spin3_and_higher_minimum_m_over_H"] is None


def test_eight_vertex_spin_trace_against_ordered_clifford_product():
    from collections import Counter
    from itertools import product

    from planar import loop_tensor

    def append(mask, word):
        flips = 0
        for index in word:
            flips += sum((mask >> j) & 1 for j in range(index+1, 10))
            mask ^= 1 << index
        return mask, (-1)**flips

    form = next(chart.form for chart in ANSAETZE if chart.label == "SO2_A55")
    loop = (0, 1, 2, 0, 3, 1, 2, 3)
    tensors = loop_tensor(10, form, 16, False, loop)
    for directions in ((0, 1, 2, 3), (2, 4, 6, 8), (9, 9, 1, 1), (3, 5, 7, 8)):
        result = Counter({(0, 0, 0): 1})
        for position in loop:
            updated = Counter()
            for (m, p, q), value in result.items():
                for blade, amplitude, factor in form:
                    word = [directions[position]] + [i for i in range(10) if (blade >> i) & 1]
                    target, sign = append(m, word)
                    updated[target, p+(amplitude == 0), q+(amplitude == 1)] += value*sign*factor
            result = updated
        index = int("".join(map(str, directions)))
        for p, q in product(range(9), repeat=2):
            observed = tensors[p, q][index] if (p, q) in tensors else 0
            assert observed == 16*(result[0, p, q] + 1j*result[1023, p, q])
