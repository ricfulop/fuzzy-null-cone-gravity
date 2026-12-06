"""Wave 25 Lane A, Unit 2: azimuthal (phi) invariance of the U2-T3 integrand.

Pumice's #1237 catch: linear-polarisation pairs carry cos(2 phi) and cos(4 phi) harmonics, so a single
linear pair integrated at fixed phi = 0 is biased. The claim-check classes use definite-J_z helicity
states, whose summed |M|^2 must be phi-independent, and so must the full-basis total. These tests
check both at fresh recomputation points, and check that the trap is real for single linear pairs.

Run from this folder:
  python3 -I -B -m pytest -p no:cacheprovider -W error -q test_u2t3_phi_invariance.py
"""
import os

import mpmath as mp

import u2t3_claim_check as cc
import unit2_hgamma_port as hp

DPS = 60
TOL = mp.mpf("1e-30")
TRAP_MIN = mp.mpf("1e-6")
BETA = mp.mpf("0.8")
C = mp.mpf("0.3")
BANNED = chr(111) + chr(114) + chr(120)  # built at run time, never written literally
HERE = os.path.dirname(os.path.abspath(__file__))
NEW_FILES = ["test_u2t3_phi_invariance.py"]


def kin_phi(beta, c, phi):
    """Same kinematics as u2t3_claim_check.kin_beta, with the final state at azimuth phi."""
    energy = 1 / mp.sqrt(1 - beta ** 2)
    p = beta * energy
    st = mp.sqrt(1 - c ** 2)
    z = mp.mpf(0)
    return {
        "k1": [energy, z, z, energy],
        "k2": [energy, z, z, -energy],
        "p1": [energy, p * st * mp.cos(phi), p * st * mp.sin(phi), p * c],
        "p2": [energy, -p * st * mp.cos(phi), -p * st * mp.sin(phi), -p * c],
    }


def pair_values(kin):
    """Linear pairs (photon EX/EY x graviton plus/cross), and the four helicity channels."""
    m = mp.mpf(1)
    lin = {}
    for en, e in (("EX", hp.EX), ("EY", hp.EY)):
        for tn, t in hp.graviton_tt_basis().items():
            lin[en + "_" + tn] = mp.re(hp.squared(hp.amplitude(kin, e, t, m), kin, m))
    hel = {}
    for name, (e, t) in cc.combo_table().items():
        hel[name] = mp.re(hp.squared(hp.amplitude(kin, e, t, m), kin, m))
    return lin, hel


def test_full_basis_total_is_phi_invariant():
    with mp.workdps(DPS):
        lin0, _ = pair_values(kin_phi(BETA, C, mp.mpf(0)))
        lin1, _ = pair_values(kin_phi(BETA, C, mp.pi / 4))
        t0 = sum(lin0.values())
        t1 = sum(lin1.values())
        assert abs(t1 - t0) <= TOL * abs(t0)


def test_each_helicity_channel_is_phi_invariant():
    with mp.workdps(DPS):
        _, h0 = pair_values(kin_phi(BETA, C, mp.mpf(0)))
        _, h1 = pair_values(kin_phi(BETA, C, mp.pi / 4))
        for name in h0:
            assert abs(h1[name] - h0[name]) <= TOL * abs(h0[name]), name


def test_single_linear_pairs_are_phi_dependent():
    with mp.workdps(DPS):
        lin0, _ = pair_values(kin_phi(BETA, C, mp.mpf(0)))
        lin1, _ = pair_values(kin_phi(BETA, C, mp.pi / 4))
        worst = max(abs(lin1[k] - lin0[k]) / abs(lin0[k]) for k in lin0)
        assert worst > TRAP_MIN


def test_banned_token_absent_from_new_files():
    for name in NEW_FILES:
        assert BANNED not in name.lower()
        with open(os.path.join(HERE, name), "r", encoding="utf-8") as fh:
            assert BANNED not in fh.read().lower(), name
