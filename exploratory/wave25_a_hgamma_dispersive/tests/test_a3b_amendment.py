"""A3b gate amendment 01: pinned to the frozen gate, Jacob-Wick indices checked against the spinor kit."""
import hashlib
import json
import math
import os
import sys

import pytest

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "src"))
import compton_feynman as C  # noqa: E402
import strict_json  # noqa: E402  (src on sys.path via conftest)

AMD = os.path.join(HERE, "a3b", "design_gate_amendment_01.json")
SP = ("g", "h", "g", "h")


def _strict(path):
    with open(path) as f:
        return strict_json.load(f)


def _sha(rel):
    with open(os.path.join(HERE, rel), "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def jw(h_gamma, h_grav):
    return h_gamma - h_grav


def _power(lam, theta0):
    a = [abs(C.kit_amplitude(1.0, theta0(t), 0.3, SP, lam)) for t in (1e-3, 2e-3)]
    return None if a[0] < 1e-30 else math.log(a[1] / a[0]) / math.log(2)


def test_amendment_pins_frozen_gate():
    a = _strict(AMD)
    assert a["amends"]["sha256"] == _sha("a3b/design_gate.json")
    assert a["amends"]["verdict_py_sha256"] == _sha("a3b/verdict.py")
    assert a["pass_rules_changed"] is False and a["verdict_classes_changed"] is False
    assert "running tracked jobs < 2" in a["A2_launch_gate"]["corrected_spec"]


def test_states_are_jacob_wick():
    st = _strict(AMD)["A1_G1_helicity_indices"]["states"]
    for k, v in st.items():
        hg, hh = (int(x) for x in k.strip("()").split(","))
        assert v == jw(hg, hh)
    assert sorted(st.values()) == [-3, -1, 1, 3]


@pytest.mark.parametrize("lam", [l for l in C._lams(SP)])
def test_angular_powers_match_jacob_wick(lam):
    li, lo = jw(lam[0], lam[1]), jw(lam[2], lam[3])
    fwd = _power(lam, lambda t: t)
    bwd = _power(lam, lambda t: math.pi - t)
    if li != lo:
        assert fwd is None and bwd is None
        return
    assert abs(fwd - (abs(lo - li) - 2)) < 1e-3
    assert abs(bwd - (abs(lo + li) - 2)) < 1e-3


def test_mutation_sum_convention_fails():
    """Using lambda = h_gamma + h_grav mispredicts the backward power of a nonzero channel."""
    lam = (1, -2, 1, -2)
    bwd = _power(lam, lambda t: math.pi - t)
    wrong = abs(2 * (lam[0] + lam[1])) - 2
    assert abs(bwd - wrong) > 0.5


def test_amendment_02_pins_gate_amendment_01_and_v2():
    a = _strict(os.path.join(HERE, "a3b", "design_gate_amendment_02.json"))
    assert a["amends"]["sha256"] == _sha("a3b/design_gate.json")
    assert a["amends"]["after_amendment_01_sha256"] == _sha("a3b/design_gate_amendment_01.json")
    assert a["pass_rules_changed"] is False and a["verdict_classes_changed"] is False
    v2 = _sha("results/beta_g2_handoff_v2.json")
    assert v2 in a["B1_beta_input"]["amended_value"]
    frozen = _strict(os.path.join(HERE, "a3b", "design_gate.json"))
    assert _sha("results/beta_g2_handoff.json") in frozen["inputs_frozen"]["beta_value"]


def test_amendment_03_pins_and_sixth_channel():
    a = _strict(os.path.join(HERE, "a3b", "design_gate_amendment_03.json"))
    assert a["amends"]["sha256"] == _sha("a3b/design_gate.json")
    assert a["amends"]["verdict_py_sha256"] == _sha("a3b/verdict.py")
    assert a["amends"]["after_amendment_01_sha256"] == _sha("a3b/design_gate_amendment_01.json")
    chans = _strict(AMD)["A1_G1_helicity_indices"]["channels"] + [a["C1_sixth_channel"]["added"]]
    st = _strict(AMD)["A1_G1_helicity_indices"]["states"]
    pairs = {frozenset((st[c["in"]], st[c["out"]])) for c in chans}
    # parity (lambda -> -lambda) orbits of unordered pairs from {-3,-1,1,3}, diagonal included: 6 classes
    orbits = {frozenset({p, frozenset(-x for x in p)}) for p in
              {frozenset((x, y)) for x in (-3, -1, 1, 3) for y in (-3, -1, 1, 3)}}
    covered = {o for o in orbits if any(p in o for p in pairs)}
    assert len(orbits) == 6 and covered == orbits


def test_guarded_verdict_scope():
    sys.path.insert(0, os.path.join(HERE, "a3b"))
    import verdict_guarded as VG
    assert VG.verdict("PASS", "PASS", "PASS", "PASS") == "A3B-PASS"
    assert VG.verdict("PASS", "PASS", "KERNEL_MISMATCH", "HOLD") == "A3B-KERNEL-MISMATCH"
    for bad in (("PASS", "PASS", "PASS", "KERNEL_MISMATCH"), ("KERNEL_MISMATCH", "PASS", "PASS", "PASS"),
                ("PASS", "HOLD", "PASS", "PASS"), ("PASS", "PASS", "HOLD", "PASS")):
        with pytest.raises(ValueError):
            VG.verdict(*bad)
