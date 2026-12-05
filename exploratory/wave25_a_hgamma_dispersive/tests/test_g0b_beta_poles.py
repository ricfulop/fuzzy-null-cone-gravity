"""D64: beta-split G0b graviton-pole record and the kit beta vertex used in the cuts."""
import os
import random
import sys

import mpmath as mp

import beta3_mp as B3
import contact_basis as CB
import g0b_bcfw as B
import g0b_kin as K
import strict_json

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "a3b"))
import g0b_beta_graviton_pole as GP  # noqa: E402
import g0b_beta_photon_pole as PP  # noqa: E402


def test_graviton_pole_record():
    with open(os.path.join(HERE, "results", "a3b_g0b_beta_graviton_pole.json")) as f:
        d = strict_json.load(f)
    assert d["dps"] == 30 and d["circle_radius_rel"] == "1e-5"
    for row in d["rows"]:
        assert abs(mp.mpf(row["c_real"]) - 1) < mp.mpf("1e-18")  # c = +1: engine beta = A1b-4 beta, sign +
        assert abs(mp.mpf(row["c_imag"])) < mp.mpf("1e-30")
        assert mp.mpf(row["beta0_residue_rel"]) < mp.mpf("1e-25") and mp.mpf(row["beta2_residue_rel"]) < mp.mpf("1e-25")
    assert d["pass_1e-20"] is False  # recorded honestly: 2.0e-19 at dps 30 misses the pre-set 1e-20 by one digit


def test_kit_beta_vertex_equals_d50_vertex_times_minus_4():
    mod, _ = B3.build()
    mp.mp.dps = 40
    rng = random.Random(5)
    ref = ([mp.mpc(3, 1), mp.mpc(-2, 5)], [mp.mpc(1, -4), mp.mpc(7, 2)])
    for kind, hels in (("sq", (1, 1, 2)), ("ang", (-1, -1, -2))):
        l, lt = B3.kin3(rng, kind)
        v = B3.amp3(mod, "beta", hels, l, lt, ref)
        assert abs(GP.m3_beta_kit(hels, l, lt) - (-4) * v) < mp.mpf(10) ** -30 * abs(v)
        assert GP.m3_beta_kit((1, -1, 2), l, lt) == 0


def test_photon_pole_cuts_finite_on_pole():
    mp.mp.dps = 30
    lam, lt = K.spinors_mp(*CB.kinematics(random.Random(11)))
    z0 = -B.ang(lt[1], lt[0]) / B.ang(lt[1], lt[2])
    L, Lt = B.shift(lam, lt, 0, 2, z0)
    assert abs(B.ang(Lt[0], Lt[1])) < mp.mpf(10) ** -25
    lP, ltP = B.factor_square(L, Lt, 0, 1)
    cmin, cbeta = PP.cuts(L, Lt, lP, ltP)
    assert abs(cmin) > 1 and abs(cbeta) > 1


def test_photon_pole_pins_graviton_record(tmp_path, monkeypatch):
    """@helix #3071: the photon pole reads both graviton rows and pins the record by sha256 and dps."""
    import hashlib
    name = "a3b_g0b_beta_graviton_pole.json"
    with open(os.path.join(HERE, "results", name), "rb") as f:
        raw = f.read()
    mp.mp.dps = 30
    sha, dps, c_mm, c_pp = PP.graviton_reference(name)
    assert sha == hashlib.sha256(raw).hexdigest() and dps == 30
    assert abs(c_mm - 1) < mp.mpf("1e-18") and abs(c_pp - 1) < mp.mpf("1e-18") and c_mm != c_pp
    # mutation: a tampered record changes the pin
    (tmp_path / "results").mkdir()
    (tmp_path / "results" / name).write_bytes(raw.replace(b"0.99999999999999999979981", b"0.99999999999999999979982"))
    monkeypatch.setattr(PP, "HERE", str(tmp_path))
    assert PP.graviton_reference(name)[0] != sha
