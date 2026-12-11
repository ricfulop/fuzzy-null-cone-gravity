import copy
import json
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import verdict as v


@pytest.fixture()
def evidence(tmp_path):
    d = v.load(v.ROOT / "design_gate.json")
    row = dict(stable=True, crossing=True, early_valid=True, ct_squared=1, delta_chi2=-17,
               gamma_abs=0, gdot_abs_per_year=0, bbn_abs=0, screening_derived=True)
    hashes = {}
    for rel in (*d["results"], "inputs/provenance.json"):
        p = tmp_path / rel
        p.parent.mkdir(exist_ok=True)
        p.write_text("{}")
        hashes[rel] = v.digest(p)
    return {
        "schema": d["schema"], "sha256": hashes, "background_grid_complete": True,
        "fits": {m: {r: {c: copy.copy(row) for c in d["calibrations"]} for r in d["regimes"]}
                 for m in d["models"]},
        "orbifold": dict(exact_scoped_no_go=False, target_constructed=True, a0=-129,
                         tachyon_free=True, modular_dps=50),
        "certification": dict(theorems=24, mutations_killed=24, imports=0, axioms=0, sorries=0,
                              lean_version="4.36.0", pins=5, vbm_writes=0, paid_usd=0, remote_launches=0),
    }


def evaluate(tmp_path, e):
    path = tmp_path / "evidence.json"
    path.write_text(json.dumps(e))
    return v.read_verdict(path, tmp_path)


def test_viable(tmp_path, evidence):
    assert evaluate(tmp_path, evidence) == v.UNSCREENED


def test_screened(tmp_path, evidence):
    for family in evidence["fits"].values():
        for row in family["unscreened"].values():
            row["gamma_abs"] = 2.3e-5
    assert evaluate(tmp_path, evidence) == v.SCREENED
    for family in evidence["fits"].values():
        for row in family["screened"].values():
            row["screening_derived"] = False
    assert evaluate(tmp_path, evidence) == v.OBSTRUCTED


def test_parity_obstruction(tmp_path, evidence):
    evidence["orbifold"].update(exact_scoped_no_go=True, target_constructed=False, a0=None,
                                tachyon_free=False, modular_dps=0)
    assert evaluate(tmp_path, evidence) == v.OBSTRUCTED


@pytest.mark.parametrize("key,value", [
    ("stable", 1), ("crossing", 0), ("screening_derived", 0.0), ("early_valid", None),
    ("ct_squared", True), ("delta_chi2", "-17"), ("gamma_abs", -1),
    ("bbn_abs", float("inf")), ("delta_chi2", float("nan")), ("extra", 1),
])
def test_fit_schema(tmp_path, evidence, key, value):
    evidence["fits"]["plus_ads"]["screened"]["theta_rd"][key] = value
    assert evaluate(tmp_path, evidence) == v.INVALID


@pytest.mark.parametrize("key,value", [
    ("pins", 4), ("imports", False), ("axioms", 0.0), ("vbm_writes", 1), ("paid_usd", False),
    ("remote_launches", True), ("mutations_killed", 23), ("theorems", 23),
    ("lean_version", "4.36"), ("extra", 1),
])
def test_certificate_schema(tmp_path, evidence, key, value):
    evidence["certification"][key] = value
    assert evaluate(tmp_path, evidence) == v.INVALID


@pytest.mark.parametrize("raw", [
    '{"schema":"5.4","schema":"5.4"}', '{"x": [1e999]}', '{"x":NaN}',
    '{"x": Infinity}', '{"x": -Infinity}', '{"x":{"k":1,"k":2}}',
])
def test_json_rejection(tmp_path, raw):
    path = tmp_path / "invalid.json"
    path.write_text(raw)
    with pytest.raises(ValueError):
        v.load(path)


def test_archive_tamper(tmp_path, evidence):
    (tmp_path / "results/background.json").write_text("[]")
    assert evaluate(tmp_path, evidence) == v.INVALID


@pytest.mark.parametrize("value", [0, 0.0, None, "false"])
def test_no_boolean_coercion(value):
    assert not v.strict_equal({"f": [value]}, {"f": [False]})
