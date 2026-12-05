"""A3b G1 (D38): six-class kernels regular on the cuts; prefactors strip the d^J half-angle factors; PSD control."""
import json
import os
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "a3b"))
import g1_kernel_table as K  # noqa: E402


def test_live_equals_serialized():
    with open(os.path.join(HERE, "results", "a3b_g1_kernel_table.json")) as f:
        stored = json.load(f, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))
    live = K.build()
    assert stored == live and live["psd_harness_control_nonneg_real"] is True
    key = "d_over_half_angle_polynomial_in_cos_J_le_%d" % K.JMAX
    assert all(r[key] for r in live["classes"].values())
    exact = {k for k, r in live["classes"].items() if r["P_strips_exactly_half_angle_times_power_of_s"]}
    assert exact == set(K.CLASSES) - {"flip_-1_+1"}
    assert live["classes"]["flip_-1_+1"]["abs_P_over_half_angle"] == "s*t**2"  # s-independent extra t^2: no s-pole


def test_mutation_swapped_half_angle_fails(monkeypatch):
    real = K.half_angle
    monkeypatch.setattr(K, "half_angle", lambda li, lo: (None,) + real(li, lo)[:0] + (abs(li + lo), abs(li - lo)))
    assert not K.is_poly_in_cos(3, -1, -3)  # sin^4 cos^2 instead of sin^2 cos^4
