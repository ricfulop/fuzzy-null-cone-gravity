"""D88: second photon pole s14 = 0 of the elastic configuration, engine-free (kit 4-point vs kit 3-point cuts)."""
import os
import random
import sys

import mpmath as mp
import pytest

import contact_basis as CB
import g0b_bcfw as B
import g0b_kin as K
import treekit as T

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "a3b"))
import g0b_beta_photon_pole_s14 as P  # noqa: E402

SP = ("g", "h", "g", "h")


def _setup(seed):
    lam, lt = K.spinors_mp(*CB.kinematics(random.Random(seed)))
    z0, kin, dsdz = P.pole(lam, lt)
    L, Lt = kin(z0)
    lP, ltP = B.factor_angle(L, Lt, 0, 3)
    return lam, lt, z0, kin, dsdz, L, Lt, lP, ltP


@pytest.mark.parametrize("seed", [11, 17, 23])
def test_s14_cut_matches_kit_amp4_residue(seed):
    """On <14> = 0 ([3,1> shift) the kit 4-point residue equals cmin / (ds14/dz) with ratio +1 (1e-47 measured at dps
    40) on 3 kinematics, the beta cut is exactly 0 (no equal-helicity vertex), and the pole is isolated (rho > 1)."""
    mp.mp.dps = 40
    lam, lt, z0, kin, dsdz, L, Lt, lP, ltP = _setup(seed)
    assert abs(B.ang(L[0], L[3])) < mp.mpf("1e-35") and abs(B.ang(lam[2], lam[3])) > 0
    res = B.residue(lambda z: T.amp4(SP, P.HELS, *kin(z)), z0, abs(z0) * mp.mpf("1e-6"), N=8)
    cmin, cbeta = P.cuts(L, Lt, lP, ltP)
    assert cmin != 0 and abs(res / (cmin / dsdz) - 1) < mp.mpf("1e-30")
    assert cbeta == 0
    assert P.competing_pole_rho(lam, z0) > 1


@pytest.mark.parametrize("seed", [11, 17, 23])
def test_s14_square_branch_has_zero_residue(seed):
    """@photon #4480: the s12-style [1,3> shift reaches [14] = 0, where the left vertex would need h = -3; the kit
    residue there is 0 (<= 1e-50 relative at dps 40), so a 2<->4 relabel of the s12 script would test nothing."""
    mp.mp.dps = 40
    lam, lt, z0, kin, _, _, _, _, _ = _setup(seed)
    good = B.residue(lambda z: T.amp4(SP, P.HELS, *kin(z)), z0, abs(z0) * mp.mpf("1e-6"), N=8)
    w0 = -B.ang(lt[3], lt[0]) / B.ang(lt[3], lt[2])  # [41] + z [43] = 0

    def kw(z):
        return B.shift(lam, lt, 0, 2, z)
    assert abs(B.ang(kw(w0)[1][0], lt[3])) < mp.mpf("1e-35")
    bad = B.residue(lambda z: T.amp4(SP, P.HELS, *kw(z)), w0, abs(w0) * mp.mpf("1e-6"), N=8)
    assert abs(bad) < mp.mpf("1e-40") * abs(good)


def test_s14_old_continuation_mutant_fails():
    """Mutation: continuing -P as (lam, -lt) instead of the kit's |-p> = i|p> flips the minimal cut sign (D77)."""
    mp.mp.dps = 40
    _, _, _, _, _, L, Lt, lP, ltP = _setup(11)
    cmin, _ = P.cuts(L, Lt, lP, ltP)
    old = sum(B.m3_safe(["g", "h", "g"], [P.HELS[0], P.HELS[3], h], [L[0], L[3], lP], [Lt[0], Lt[3], [-x for x in ltP]])
              * B.m3_safe(["g", "h", "g"], [P.HELS[2], P.HELS[1], -h], [L[2], L[1], lP], [Lt[2], Lt[1], ltP])
              for h in (1, -1))
    assert old != 0 and abs(old / cmin + 1) < mp.mpf("1e-35")


def test_s14_grade_semantics():
    mp.mp.dps = 30
    one, z, t = mp.mpf(1), mp.mpf(0), mp.mpf("1e-20")
    assert P.grade(one, z, z, mp.mpc(0))["pass_1e-20"] is True
    assert P.grade(-one, z, z, mp.mpc(0))["pass_1e-20"] is False  # signed: ratio -1 fails
    assert P.grade(one + mp.mpf("1e-19"), z, z, mp.mpc(0))["pass_1e-20"] is False
    assert P.grade(one, 2 * t, z, mp.mpc(0))["pass_1e-20"] is False  # a beta-linear s14 residue fails
    assert P.grade(one, z, 2 * t, mp.mpc(0))["pass_1e-20"] is False
    assert P.grade(one, z, z, mp.mpc(1))["pass_1e-20"] is False  # a nonzero beta cut fails
    assert P.grade(one, mp.nan, z, mp.mpc(0))["pass_1e-20"] is False


def test_s14_cli():
    assert P.parse_args([]) == ({"dps": 30, "seed": 11, "rel_r": "1e-5"}, "a3b_g0b_beta_photon_pole_s14.json")
    assert P.parse_args(["60", "1e-4", "17"]) == ({"dps": 60, "seed": 17, "rel_r": "1e-4"},
                                                   "a3b_g0b_beta_photon_pole_s14_dps60_seed17.json")
    with pytest.raises(SystemExit):
        P.parse_args(["60", "1e-4", "17", "x"])
