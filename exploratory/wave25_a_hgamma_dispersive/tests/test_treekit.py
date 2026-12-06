"""A1 tree-kit tests: headline numbers, physics checks, mutation and tamper tests, hygiene."""
import copy
import os

import mpmath as mp
import pytest

import checks
import reproduce
import treekit as T
import strict_json  # noqa: E402  (src on sys.path via conftest)

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULT = os.path.join(HERE, "results", "a1_treekit_checks.json")
BANNED = "".join(map(chr, (111, 114, 120)))


def _strict_load(path):
    def bad(x):
        raise ValueError(f"non-RFC-8259 constant {x}")
    with open(path) as f:
        return strict_json.load(f)


@pytest.fixture(scope="module")
def fresh():
    return reproduce.build()


def test_factorization_all_channels(fresh):
    f = fresh["factorization"]
    assert f["n_assignments"] == 256
    assert f["n_channel_checks"] == 3072
    assert f["n_nonzero_residues"] == 300
    assert f["n_nonzero_amplitudes"] == 36  # 6 hhhh + 6 gggg + 24 Compton-type
    assert f["max_rel_residue_error"] < 1e-20


def test_forward_limit_universal_attraction(fresh):
    for key, (re, im) in fresh["forward_limit_ratio"].items():
        assert abs(re - 1.0) < 1e-12, key
        assert abs(im) < 1e-12, key


def test_serialized_matches_recompute(fresh):
    assert _strict_load(RESULT) == strict_json.loads(strict_json.dumps(fresh, sort_keys=True))


@pytest.mark.parametrize("path", [("factorization", "n_nonzero_amplitudes"),
                                  ("factorization", "max_rel_residue_error"),
                                  ("forward_limit_ratio", "ghgh:+")])
def test_handoff_tamper_detected(fresh, path):
    data = copy.deepcopy(_strict_load(RESULT))
    v = data[path[0]][path[1]]
    data[path[0]][path[1]] = ([v[0] * -1.0, v[1]] if isinstance(v, list) else v * 2 + 1)
    assert data != strict_json.loads(strict_json.dumps(fresh, sort_keys=True))


def test_mutation_compton_sign_breaks_checks():
    def mutated(sp, hl, l, lt):
        a = T.amp4(sp, hl, l, lt)
        if sorted(sp) == ["g", "g", "h", "h"]:
            return -a
        return a
    fwd = checks.forward_sweep(amp4=mutated)
    assert fwd["ghgh:+"][0] < 0  # attraction lost
    fac = checks.factorization_sweep(amp4=mutated)
    assert fac["max_rel_residue_error"] > 0.5


def test_mutation_photon_vertex_sign_breaks_factorization(monkeypatch):
    monkeypatch.setattr(T, "ETA_PHOTON", 1)
    fac = checks.factorization_sweep()
    assert fac["max_rel_residue_error"] > 0.5


def test_odd_photon_number_vanishes():
    mp.mp.dps = 30
    import random
    l, lt = T.kin_degenerate(random.Random(7), 0, 1, "ang", mp.mpf("0.3"))
    for sp, hl in T.all_assignments():
        if sp.count("g") % 2:
            assert T.amp4(sp, hl, l, lt) == 0


def test_hygiene_banned_token_and_json():
    for root, _, files in os.walk(HERE):
        if "__pycache__" in root:
            continue
        for f in files:
            p = os.path.join(root, f)
            if f.endswith(".pyc"):
                continue
            with open(p, "rb") as fh:
                assert BANNED.encode() not in fh.read().lower(), p
            if f.endswith(".json"):
                _strict_load(p)


# ----------------------------------------------------------------- unit A3a (fermions)

def test_a3a_fermion_factorization(fresh):
    f = fresh["a3a_fermion"]["factorization"]
    assert f["n_assignments"] == 896
    assert f["n_channel_checks"] == 10752
    assert f["n_nonzero_residues"] == 288
    assert f["n_nonzero_amplitudes"] == 48  # 24 ffhh + 24 ffgg
    assert f["max_rel_residue_error"] < 1e-20


def test_a3a_fermion_forward_uniform_phase(fresh):
    vals = fresh["a3a_fermion"]["forward_limit_ratio_phased"]
    assert len(vals) == 16
    for key, (re, im) in vals.items():
        assert abs(re - 1.0) < 1e-12 and abs(im) < 1e-12, key


def test_a3a_tamper_detected(fresh):
    data = copy.deepcopy(_strict_load(RESULT))
    data["a3a_fermion"]["factorization"]["n_nonzero_amplitudes"] = 47
    assert data != strict_json.loads(strict_json.dumps(fresh, sort_keys=True))


def test_a3a_mutation_antimhv_sign(monkeypatch):
    monkeypatch.setattr(T, "ETA_FERMION_ANTI_MHV", 1)
    fac = checks.factorization_sweep(alphabet="hgf", fermion_only=True)
    assert fac["max_rel_residue_error"] > 0.5


def test_a3a_mutation_compton_sign(monkeypatch):
    monkeypatch.setattr(T, "SIGMA_FH", -1)
    fwd = checks.fermion_forward_sweep()
    assert fwd["fhfh:++"][0] < 0
