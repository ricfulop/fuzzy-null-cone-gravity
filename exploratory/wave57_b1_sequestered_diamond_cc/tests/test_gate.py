"""Tamper the frozen gate at JSON and typed-evidence boundaries."""
from copy import deepcopy
import json
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from verdict import classify, digest, INVALID, load, read_verdict, ROOT


@pytest.fixture
def valid(tmp_path):
    design = load(ROOT / "design_gate.json")
    hashes = {}
    for name in design["source_files"]:
        p = tmp_path / name
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(name)
        hashes[name] = digest(tmp_path, name)
    model = dict(derived=True, full_likelihood=True, early_eft=True, locality=True,
                 couplings_fixed=True, electron_delta_a=0, casimir_fraction=0,
                 microscope_eta=0, p_value=.5)
    return dict(schema="5.4", sha256=hashes,
                s1=dict(global_identity=True, flux_identity=True, decades=120,
                        shift_residual=0, phase_max_ratio=.5),
                s2=dict(integer_levels=True, tachyon_free=True, triality_matched=True,
                        supertrace=-129, mismatch_absorbed=False, dps=120, level=1400,
                        dex={"0.08": 63, "0.05": 63}, convergence_dex={"0.08": 6, "0.05": 6},
                        controls=True),
                s3={name: deepcopy(model) for name in design["models"]},
                s4=dict(version="4.36.0", theorems=24, axioms=0, warnings=0, imports=0,
                        sorries=0, mutations=24, killed=24, pins=3, vbm_writes=0))


@pytest.mark.parametrize("path,value", [
    (("schema",), 5.4), (("s1", "global_identity"), 1), (("s1", "shift_residual"), False),
    (("s1", "phase_max_ratio"), -1), (("s1", "decades"), float("inf")),
    (("s1", "spurious"), 0), (("s2", "supertrace"), True), (("s2", "dps"), 120.0),
    (("s2", "level"), -1), (("s2", "dex", "0.05"), float("nan")),
    (("s2", "dex", "0.03"), 60), (("s3", "rigid", "p_value"), 1.01),
    (("s3", "rigid", "casimir_fraction"), -0.1), (("s3", "rigid", "early_eft"), 0),
    (("s4", "killed"), 25), (("s4", "vbm_writes"), 1), (("s4", "axioms"), -1),
    (("s4", "theorems"), True), (("sha256", "physics.py"), "0"*64),
    (("sha256", "../elsewhere"), "0"*64), (("s3", "fifth_model"), {}),
])
def test_tamper(valid, tmp_path, path, value):
    node = valid
    for key in path[:-1]:
        node = node[key]
    node[path[-1]] = value
    assert classify(valid, tmp_path) == INVALID


@pytest.mark.parametrize("raw", [
    '{"x":1,"x":2}', '{"x":{"y":1,"y":2}}', '{"x":NaN}', '{"x":Infinity}',
    '{"x":-Infinity}', '{"x":1e400}', '{',
])
def test_invalid_json(tmp_path, raw):
    path = tmp_path / "a.json"
    path.write_text(raw)
    assert read_verdict(path, tmp_path) == INVALID


def test_missing_source(valid, tmp_path):
    (tmp_path / "physics.py").unlink()
    assert classify(valid, tmp_path) == INVALID


def test_missing_key(valid, tmp_path):
    del valid["s1"]["decades"]
    assert classify(valid, tmp_path) == INVALID


def test_legal_transitions(valid, tmp_path):
    path = tmp_path / "evidence.json"
    path.write_text(json.dumps(valid))
    assert read_verdict(path, tmp_path) == "BOUNDARY1_SEQUESTERED_CC_VIABLE"
    valid["s1"]["phase_max_ratio"] = 2
    assert classify(valid, tmp_path) == "BOUNDARY1_PARTIALLY_RESOLVED"
    valid["s1"]["flux_identity"] = False
    assert classify(valid, tmp_path) == "BOUNDARY1_OBSTRUCTED"
