"""D89: engine-free inventory of live beta^1 / beta^2 factorization cuts (which engine pole checks G0b needs)."""
import hashlib
import os
import sys

import mpmath as mp
import pytest

import strict_json

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "a3b"))
import g0b_pole_inventory as I  # noqa: E402

# (config, channel, branch, beta0, beta1, beta2) for every row with a live beta part
BETA_ROWS = {
    ((-1, -2, 1, 2), "s12", "square", True, False, True), ((-1, 2, 1, -2), "s14", "square", True, False, True),
    ((1, 2, -1, -2), "s12", "angle", True, False, True), ((1, -2, -1, 2), "s14", "angle", True, False, True),
    ((-1, 2, -1, -2), "s12", "angle", False, True, False), ((-1, 2, -1, -2), "s13", "square", False, True, False),
    ((-1, 2, -1, -2), "s14", "square", False, True, False), ((1, -2, 1, 2), "s12", "square", False, True, False),
    ((1, -2, 1, 2), "s13", "angle", False, True, False), ((1, -2, 1, 2), "s14", "angle", False, True, False),
    ((-1, -2, -1, 2), "s12", "square", False, True, False), ((-1, -2, -1, 2), "s13", "square", False, True, False),
    ((-1, -2, -1, 2), "s14", "angle", False, True, False), ((1, 2, 1, -2), "s12", "angle", False, True, False),
    ((1, 2, 1, -2), "s13", "angle", False, True, False), ((1, 2, 1, -2), "s14", "square", False, True, False)}


def _beta_rows(d):
    return {(tuple(r["config_all_out"]), r["channel"], r["branch"], r["beta0"], r["beta1"], r["beta2"])
            for r in d["rows"] if r["beta1"] or r["beta2"]}


@pytest.mark.parametrize("seed", [11, 17, 23])
def test_inventory_beta_rows_are_seed_independent(seed):
    d = I.build(dps=40, seed=seed)
    assert _beta_rows(d) == BETA_ROWS and d["n_beta_rows"] == 16 and d["n_live_rows"] == 28
    # elastic s13 (graviton exchange between opposite-helicity photons) and elastic s14 (D88) are pure beta^0
    b0 = {(tuple(r["config_all_out"]), r["channel"], r["branch"]) for r in d["rows"] if not (r["beta1"] or r["beta2"])}
    assert ((-1, -2, 1, 2), "s13", "square") in b0 and ((-1, -2, 1, 2), "s14", "angle") in b0


def test_inventory_record_matches_build():
    with open(os.path.join(HERE, "results", "a3b_g0b_pole_inventory.json"), "rb") as f:
        raw = f.read()
    assert strict_json.loads(raw.decode("utf-8")) == strict_json.loads(strict_json.dumps(I.build(), sort_keys=True))
    assert hashlib.sha256(raw).hexdigest() == "ca685381f705aa3aaaa9415a61d51e7114578f5d1dc9ba015a76e19f84e82bba"


def test_inventory_beta_vertex_order_mutant_fails(monkeypatch):
    """Mutation: calling the beta vertex without putting the photons first drops every beta photon-pole row."""
    monkeypatch.setattr(I, "beta_vertex", lambda sp, hels, l, lt: I.m3_beta_kit(tuple(hels), l, lt)
                        if sorted(sp) == ["g", "g", "h"] else mp.mpc(0))
    rows = _beta_rows(I.build(dps=40, seed=11))
    assert rows != BETA_ROWS and not any(r[1] != "s13" and r[4] for r in rows)
