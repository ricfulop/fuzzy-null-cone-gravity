"""A3b G1 pre-design (D31): fixed-t s <-> u crossing closes the signed tree forms on the gamma h channel matrix."""
import json
import os
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "a3b"))
import g1_crossing_map as X  # noqa: E402
import strict_json  # noqa: E402  (src on sys.path via conftest)


def test_live_equals_serialized_and_closed():
    with open(os.path.join(HERE, "results", "a3b_g1_crossing_map.json")) as f:
        stored = strict_json.load(f)
    live = X.build()
    assert stored == live and live["all_closed"] is True and len(live["rows"]) == 7
    pairs = {(tuple(r["lambda_in_out"]), tuple(r["crossed_lambda_in_out"])) for r in live["rows"]}
    assert ((-1, -1), (3, 3)) in pairs and ((3, 3), (-1, -1)) in pairs and ((-1, 1), (-1, 1)) in pairs


def test_mutation_crossing_without_helicity_flip_fails(monkeypatch):
    monkeypatch.setattr(X, "cross_su", lambda lam: (lam[0], lam[3], lam[2], lam[1]))
    assert X.build()["all_closed"] is False


def test_mutation_wrong_sign_fails(monkeypatch):
    forms = dict(X.FORMS)
    forms[((1, 2, -1, -2), 2)] = lambda s, t, u: -4 * t * (s * s - u * u)
    monkeypatch.setattr(X, "FORMS", forms)
    assert X.build()["all_closed"] is False
