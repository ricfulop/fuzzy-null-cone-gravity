"""Wave 25 Lane A, Unit 2: contact (C) and s-channel photon (D) diagrams cancel for TT gravitons in the CM gauge.

Found while running u2t3_claim_check.py: the drop_D and double_C mutations give identical headline numbers, and
so do flip_A and flip_B. Both follow from C + D = 0 on the TT states of graviton_tt_basis(), which satisfy
k1 . eps = 0 (the CM radiation gauge). There the physical amplitude is the fermion-exchange part A + B alone, and
only the weight difference (w_C - w_D) can move a TT result. The identity is gauge dependent: a graviton gauge mode
with zeta . k2 = 0 gives C + D != 0 while |A + B + C + D|^2 is unchanged (board #1612). These tests check the
identity, both degeneracies and the scope boundary directly. Each carries a control that fails if the identity breaks.

Run from this folder:
  python3 -I -B -m pytest -p no:cacheprovider -W error -q test_u2t3_cd_identity.py
"""
import os

import mpmath as mp

import u2t3_claim_check as cc
import unit2_hgamma_port as hp
from unit2_photon_control import METRIC, dot

DPS = 40
TOL_REL = mp.mpf("1e-30")
NONTRIVIAL = mp.mpf("1e-3")  # amplitude scale
NONTRIVIAL_SQ = mp.mpf("1e-8")  # squared-trace scale (opposite-helicity squares are about 2e-4 at these points)
BANNED = chr(111) + chr(114) + chr(120)  # built at run time, never written literally
HERE = os.path.dirname(os.path.abspath(__file__))
NEW_FILES = ["test_u2t3_cd_identity.py"]
SAME_HELICITY = ("same_a", "same_b")
ZETA = [mp.mpf(0), mp.mpf(1), mp.mpf(0), mp.mpf(0)]  # zeta . k2 = 0 for the k2 of kin_beta, so the shift stays physical


def _points():
    return [(mp.mpf("0.8"), mp.mpf("0.3")), (mp.mpf("0.3"), mp.mpf("-0.6"))]


def _cases():
    cases = list(cc.combo_table().items())
    for en, e in (("EX", hp.EX), ("EY", hp.EY)):
        for tn, t in hp.graviton_tt_basis().items():
            cases.append((en + "_" + tn, (e, t)))
    return cases


def _mx(M):
    return max(abs(M[i, j]) for i in range(4) for j in range(4))


def _amp(kin, e, t, weights):
    return hp.amplitude(kin, e, t, mp.mpf(1), weights=weights)


def test_contact_plus_s_channel_vanishes_in_cm_gauge():
    with mp.workdps(DPS):
        for beta, c in _points():
            kin, _ = cc.kin_beta(beta, c)
            for name, (e, t) in _cases():
                ab = _mx(_amp(kin, e, t, (1, 1, 0, 0)))
                cd = _mx(_amp(kin, e, t, (0, 0, 1, 1)))
                assert ab > NONTRIVIAL, name  # control: fermion exchange is not trivially zero
                assert cd <= TOL_REL * ab, name


def test_contact_alone_is_nonzero_for_same_helicity_states():
    # control: if C were zero, the identity above would hold trivially and C - D would be zero too
    with mp.workdps(DPS):
        for beta, c in _points():
            kin, _ = cc.kin_beta(beta, c)
            for name, (e, t) in _cases():
                if name not in SAME_HELICITY:
                    continue
                c_minus_d = _mx(_amp(kin, e, t, (0, 0, 1, -1)))
                assert c_minus_d > NONTRIVIAL, name


def test_drop_D_and_double_C_give_the_same_tt_amplitude():
    # weights enter through w_C - w_D only, so (1,1,1,0) and (1,1,2,1) must agree
    with mp.workdps(DPS):
        for beta, c in _points():
            kin, _ = cc.kin_beta(beta, c)
            for name, (e, t) in _cases():
                m1 = _amp(kin, e, t, (1, 1, 1, 0))
                m2 = _amp(kin, e, t, (1, 1, 2, 1))
                assert _mx(m1 - m2) <= TOL_REL * _mx(m1), name


def test_flip_A_and_flip_B_give_equal_squared_amplitudes():
    # with C + D = 0 (CM gauge) the amplitudes are -A + B and A - B, which differ by a sign
    with mp.workdps(DPS):
        m = mp.mpf(1)
        for beta, c in _points():
            kin, _ = cc.kin_beta(beta, c)
            for name, (e, t) in _cases():
                fa = mp.re(hp.squared(_amp(kin, e, t, (-1, 1, 1, 1)), kin, m))
                fb = mp.re(hp.squared(_amp(kin, e, t, (1, -1, 1, 1)), kin, m))
                assert abs(fa) > NONTRIVIAL_SQ, name
                assert abs(fa - fb) <= TOL_REL * abs(fa), name


def _k_dot(k, eps_up):
    """The vector k^mu eps_{mu nu}."""
    low = hp.lower2(eps_up)
    return [sum(k[mu] * low[mu][nu] for mu in range(4)) for nu in range(4)]


def _trace(eps_up):
    return sum(METRIC[a] * eps_up[a][a] for a in range(4))


def _shifted(eps_up, k2):
    """eps + pure_gauge(k2, zeta): a graviton gauge mode, within the truncated vertices when zeta . k2 = 0."""
    shift = hp.pure_gauge(k2, ZETA)
    return [[eps_up[a][b] + shift[a][b] for b in range(4)] for a in range(4)]


def test_gauge_shift_breaks_cd_identity_but_not_the_squared_amplitude():
    # Scope control for C + D = 0 (board #1612). The basis states satisfy k1 . eps = 0 (CM gauge). A gauge mode with
    # zeta . k2 = 0 keeps a TT state traceless, transverse to k2 and normalised, but takes it out of that gauge. There
    # C + D is nonzero for the x-polarised and helicity photons (the y-polarised ones stay at zero at these points),
    # while the gauge-invariant squared amplitude |A + B + C + D|^2 is unchanged for every state.
    m = mp.mpf(1)
    with mp.workdps(DPS):
        for beta, c in _points():
            kin, _ = cc.kin_beta(beta, c)
            assert abs(dot(ZETA, kin["k2"])) <= TOL_REL
            for name, (e, t) in _cases():
                assert max(abs(x) for x in _k_dot(kin["k1"], t)) <= TOL_REL, name  # the CM gauge basis
                ts = _shifted(t, kin["k2"])
                assert abs(_trace(ts)) <= TOL_REL, name
                assert max(abs(x) for x in _k_dot(kin["k2"], ts)) <= TOL_REL, name
                assert max(abs(x) for x in _k_dot(kin["k1"], ts)) > NONTRIVIAL, name  # outside the CM gauge
                cd_shift = _mx(_amp(kin, e, ts, (0, 0, 1, 1)))
                if name.startswith("EY"):
                    assert cd_shift <= TOL_REL, name  # y-polarised photon: C + D stays zero at these points
                else:
                    assert cd_shift > NONTRIVIAL, name  # control: C + D is gauge dependent
                f0 = mp.re(hp.squared(_amp(kin, e, t, (1, 1, 1, 1)), kin, m))
                f1 = mp.re(hp.squared(_amp(kin, e, ts, (1, 1, 1, 1)), kin, m))
                assert abs(f1 - f0) <= TOL_REL * abs(f0), name


def test_banned_token_absent_from_new_files():
    for name in NEW_FILES:
        assert BANNED not in name.lower()
        with open(os.path.join(HERE, name), "r", encoding="utf-8") as fh:
            assert BANNED not in fh.read().lower(), name
