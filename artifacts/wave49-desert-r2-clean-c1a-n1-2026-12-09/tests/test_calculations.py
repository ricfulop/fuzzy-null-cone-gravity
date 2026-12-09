from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import desert
import matching
import rge
import transport


def test_vectorlike_gauge_coefficients():
    result = desert.gauge_checks()
    assert result["sm_measured"] == result["sm_reference"]
    assert result["vl_delta_b"] == ["4/5", "4", "4"]
    assert result["vl_delta_matrix"] == ["3/25", "3/5", "16/5", "1/5", "49", "16", "2/5", "6", "76"]


def test_portal_matching():
    parameters = rge.S_BENCH
    _, x = rge.initial_state(0, 0, 0)
    before = x[8]
    x = x.copy()
    phase = rge.Phase("full")
    rge.apply_event("S", parameters, phase, x, 0)
    assert phase.S
    assert x[9] ** 2 == pytest.approx(4 * x[10] * (x[8] - before))


def test_actual_mass_and_strict_decoupling():
    masses = [("light", 1, "dirac", 1, (1,)), ("equal", 2, "dirac", 1, (1,)),
              ("heavy", 4, "complex_scalar", 1, (1,))]
    called = []
    def alpha(mass):
        called.append(mass)
        return 1
    shift, included = matching.threshold(2, masses, alpha)
    assert called == [4]
    assert included == [{"field": "heavy", "mass": 4}]
    assert shift["g_2"] == F(2, 45) / 4 ** 4
    assert shift["f_2"] == F(1, 30) / 4 ** 4
    assert shift["beta"] < 0


def test_live_negative_controls():
    gate, bounds, _ = matching.live_gate()
    for row in matching.controls(gate, bounds):
        allowed = {"g3": "REJECT_COUPLED_SDP", "coupled": "REJECT_COUPLED_SDP",
                   "locked_pole": "FAIL_CLOSED_INVALID", "missing": "FAIL_CLOSED_INVALID"}
        assert row["native_status"] == allowed[row["name"]]
        if row["name"] == "locked_pole":
            assert row["validation_errors"] == ["invalid_m_IR_over_M_must_be_in_(0,1/100]:out_of_range"]
        elif row["name"] == "missing":
            assert row["validation_errors"] == ["missing_required_key:g_2"]
        elif row["name"] == "coupled":
            assert row["active_family"] == "coupled"


def test_anchor_against_independent_solver():
    first, second = desert.anchors(g2=0.5808, g_y=0.4186)
    assert first["sin_delta"] == second["sin_delta"] == pytest.approx(0.0466, rel=0.01)
    for row in (first, second):
        assert row["eta_B"] == pytest.approx(6.12e-10, rel=1e-5, abs=0)
        assert row["delta_neff"] == pytest.approx(0.0183, rel=0.01)


def test_stream_integrity(capsys):
    import json

    name = "test.json"
    data = {"s": [sha256(str(i).encode()).hexdigest() for i in range(200)]}
    entry = transport.emit(name, data)
    print("LEDGER " + json.dumps({"files": {name: entry}}))
    print("SUMMARY complete")
    log = capsys.readouterr().out
    assert entry["chunks"] > 1
    assert transport.decode(log)[0][name] == transport.json_bytes(data)
    with pytest.raises(ValueError):
        transport.decode("\n".join(log.splitlines()[1:]))
