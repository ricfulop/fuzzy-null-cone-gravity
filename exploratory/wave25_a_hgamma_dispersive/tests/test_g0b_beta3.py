"""D50: A1b-4 gamma gamma h 3-point vertices (mp port) in the kit normalization."""
import json
import os
import random
import sys

import mpmath as mp
import pytest

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "src"))
sys.path.insert(0, os.path.join(HERE, "a3b"))
import beta3_mp as B  # noqa: E402
import g0b_beta3 as G  # noqa: E402
import strict_json  # noqa: E402  (src on sys.path via conftest)


def test_record_passes_and_matches_disk():
    d = G.build()
    assert d["pass"] is True
    with open(os.path.join(HERE, "results", "a3b_g0b_beta3.json")) as f:
        disk = strict_json.load(f)
    assert disk["pass"] is True and disk["kit_normalized_beta_3pt"] == d["kit_normalized_beta_3pt"]


def test_mixed_zero_improves_with_precision():
    a = float(G.build(dps=40)["max_deviations"]["beta_mixed_rel"])
    b = float(G.build(dps=60)["max_deviations"]["beta_mixed_rel"])
    assert b < a * 1e-15


def test_mutation_wrong_helicity_form_refused():
    mod, _ = B.build()
    mp.mp.dps = 40
    l, lt = B.kin3(random.Random(5), "sq")
    ref = ([mp.mpc(3, 1), mp.mpc(-2, 5)], [mp.mpc(1, -4), mp.mpc(7, 2)])
    b = B.amp3(mod, "beta", (1, 1, 2), l, lt, ref)
    right = B.ang(lt[0], lt[2]) ** 2 * B.ang(lt[1], lt[2]) ** 2
    wrong = B.ang(lt[0], lt[1]) ** 2 * B.ang(lt[1], lt[2]) ** 2
    assert abs(b / right + mp.mpf(1) / 2) < mp.mpf(10) ** -30
    assert abs(b / wrong + mp.mpf(1) / 2) > mp.mpf(10) ** -3


def test_missing_subs_anchor_refused(monkeypatch):
    monkeypatch.setattr(B, "SUBS", B.SUBS + [("this anchor is absent", "x")])
    with pytest.raises(ValueError, match="anchor missing"):
        B.build()
