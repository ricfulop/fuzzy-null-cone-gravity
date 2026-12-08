from fractions import Fraction

import numpy as np
import pytest

import boosts
import certificates
import provenance
import qpr


def test_symbolic_edge_and_stretched_norms():
    result = certificates.run()
    for row in result["probe_squared"] + result["edge_squared"]:
        assert row["contains_expected_to_width_1e_45"]
        assert Fraction(row["symbolic"]["squared"]) == Fraction(row["expected_rational"])
    states = result["probe_squared"][:2]
    assert [len(row["symbolic"]["components"]) for row in states] == [2, 2]


def test_two_step_words_and_ceiling_are_both_exercised():
    for row in boosts.run()["codes"]:
        assert row["nullity"] > 0
        assert row["energy_intertwining_residual"] < 1e-10
        assert row["ceiling_forbidden_norm"] == 0
        assert row["encoded_forbidden_first_step"] > 0.1
        assert row["retained_probe"] < 1e-10
        assert row["ceiling_probe"] == pytest.approx(5*np.sqrt(109)/7)
        assert row["ceiling_edge"] == pytest.approx(2)


def test_fusion_composition_and_interacting_trajectory():
    q = qpr.run()
    for row in q:
        assert len(set(row["cut_counts"])) == 1
        assert max(r["entropy_nats"] for r in row["samples"]) > 0.02
        assert max(r["paired_spectral_l1"] for r in row["samples"]) < 1e-10


@pytest.mark.parametrize("bad_json", ['{"a":0,"a":1}', '{"a":Infinity}', '{"a":NaN}', '{"a":-Infinity}'])
def test_strict_json_rejects_ambiguous_inputs(bad_json):
    with pytest.raises(ValueError):
        provenance.strict_load(bad_json)
