"""A3b G0c: dimension-8 gamma gamma h h contact basis; exact enumeration, operator span, controls, tamper."""
import json
import os
import random

import contact_basis as CB

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _strict(path):
    def no_dup(pairs):
        keys = [k for k, _ in pairs]
        if len(keys) != len(set(keys)):
            raise ValueError("duplicate key")
        return dict(pairs)
    with open(path) as f:
        return json.load(f, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)), object_pairs_hook=no_dup)


def _grade(d):
    s = d["sectors"]
    ok = (d["operators_in_basis_span_all_sectors"] is True and d["operators_reference_spinor_independent"] is True
          and d["operator_span_rank"] == d["total_basis_dimension"] == sum(v["basis_rank"] for v in s.values()) > 0
          and all(v["operators_in_span"] is True for v in s.values()))
    return "PASS" if ok else "FAIL"


def test_serialized_counts_and_grade():
    d = _strict(os.path.join(HERE, "results", "a3b_g0c.json"))
    assert d["total_basis_dimension"] == 6 and d["operator_span_rank"] == 6
    ranks = {k: v["basis_rank"] for k, v in d["sectors"].items() if v["basis_rank"]}
    assert ranks == {"-1-1-2-2": 2, "+1+1+2+2": 2, "-1-1+2+2": 1, "+1+1-2-2": 1}
    assert d["control_allminus_rank_without_bose"] == 3 and d["control_basalt_beta2_allminus_in_span"] is True
    assert d["G0c_grade"] == _grade(d) == "PASS"
    for key, val in (("operator_span_rank", 5), ("operators_in_basis_span_all_sectors", False),
                     ("operators_reference_spinor_independent", False), ("total_basis_dimension", 7)):
        bad = dict(d)
        bad[key] = val
        assert _grade(bad) == "FAIL", key


def test_live_mixed_sector_unique_structure():
    rng = random.Random(7)
    pts = [CB.kinematics(rng) for _ in range(4)]
    hel = (-1, -1, 2, 2)
    assert len(CB.monomials(hel)) == 1 and CB.rank(CB.basis_values(hel, pts)) == 1
    for hel in ((-1, 1, -2, -2), (1, -1, 2, -2), (-1, -1, -2, 2), (1, 1, -2, 2)):
        assert CB.monomials(hel) == []


def test_live_gauge_mutation_detected():
    """A non-gauge-invariant contraction (raw polarization dot products) depends on the reference spinors."""
    rng = random.Random(11)
    lam, lt = CB.kinematics(rng)
    hel = (-1, -1, 1, 1)
    refs = ([([CB.Q(1), CB.Q(3)], [CB.Q(2), CB.Q(5)])] * 4, [([CB.Q(4), CB.Q(1)], [CB.Q(7), CB.Q(2)])] * 4)
    vals = []
    for ref in refs:
        es = [CB.lower(CB.polarization(lam[i], lt[i], hel[i], ref[i])) for i in range(4)]
        eu = [CB.polarization(lam[i], lt[i], hel[i], ref[i]) for i in range(4)]
        dot = lambda a, b: sum((es[a][m] * eu[b][m] for m in range(4)), CB.Q(0))
        vals.append(dot(0, 2) * dot(1, 3))
    assert not (vals[0] - vals[1]).iszero()
