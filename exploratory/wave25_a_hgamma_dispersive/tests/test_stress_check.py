"""A3a-2: first-principles (Dirac + Maxwell stress tensor) check that promotes D08 to a derivation."""
import copy
import json
import os

import reproduce
import stress_check as S
import strict_json  # noqa: E402  (src on sys.path via conftest)

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULT = os.path.join(HERE, "results", "a1_treekit_checks.json")


def test_kit_equals_physical_feynman_all_angles():
    summ, ratios = S.sweep()
    assert summ["n_points"] == 48
    assert summ["max_abs_ratio_minus_1"] < 1e-30
    assert len(ratios) == 48


def test_positive_energy_anchor():
    for key, (tf, tg) in S.forward_energy_densities().items():
        assert abs(tf - 2.0) < 1e-12 and abs(tg - 2.0) < 1e-12, key


def test_mutation_wrong_sign_maxwell_tensor(monkeypatch):
    monkeypatch.setattr(S, "TG_SIGN", -1)
    summ, _ = S.sweep()
    assert summ["max_abs_ratio_minus_1"] > 1.9  # ratio becomes -1: attraction lost
    assert all(tg < 0 for _, tg in S.forward_energy_densities().values())


def test_serialized_and_tamper():
    with open(RESULT) as f:
        data = strict_json.load(f)
    fresh = strict_json.loads(json.dumps(reproduce.build()["a3a2_stress_tensor_check"], sort_keys=True))
    assert data["a3a2_stress_tensor_check"] == fresh
    bad = copy.deepcopy(data)
    bad["a3a2_stress_tensor_check"]["summary"]["n_points"] = 47
    assert bad["a3a2_stress_tensor_check"] != fresh
