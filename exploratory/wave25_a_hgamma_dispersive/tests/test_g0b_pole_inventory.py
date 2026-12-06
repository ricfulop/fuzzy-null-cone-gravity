"""D89: engine-free inventory of live beta^1 / beta^2 factorization cuts (which engine pole checks G0b needs)."""
import hashlib
import os
import sys

import mpmath as mp
import pytest

import strict_json

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "a3b"))
import g0b_pole_inventory as I  # noqa: E402

# (config, channel, branch, beta0, beta1, beta2) for every row with a live beta part
BETA_ROWS = {
    ((-1, -2, 1, 2), "s12", "square", True, False, True), ((-1, 2, 1, -2), "s14", "square", True, False, True),
    ((1, 2, -1, -2), "s12", "angle", True, False, True), ((1, -2, -1, 2), "s14", "angle", True, False, True),
    ((-1, 2, -1, -2), "s12", "angle", False, True, False), ((-1, 2, -1, -2), "s13", "square", False, True, False),
    ((-1, 2, -1, -2), "s14", "square", False, True, False), ((1, -2, 1, 2), "s12", "square", False, True, False),
    ((1, -2, 1, 2), "s13", "angle", False, True, False), ((1, -2, 1, 2), "s14", "angle", False, True, False),
    ((-1, -2, -1, 2), "s12", "square", False, True, False), ((-1, -2, -1, 2), "s13", "square", False, True, False),
    ((-1, -2, -1, 2), "s14", "angle", False, True, False), ((1, 2, 1, -2), "s12", "angle", False, True, False),
    ((1, 2, 1, -2), "s13", "angle", False, True, False), ((1, 2, 1, -2), "s14", "square", False, True, False)}


def _beta_rows(d):
    return {(tuple(r["config_all_out"]), r["channel"], r["branch"], r["beta0"], r["beta1"], r["beta2"])
            for r in d["rows"] if r["beta1"] or r["beta2"]}


@pytest.mark.parametrize("seed", [11, 17, 23])
def test_inventory_beta_rows_are_seed_independent(seed):
    d = I.build(dps=40, seed=seed)
    assert _beta_rows(d) == BETA_ROWS and d["n_beta_rows"] == 16 and d["n_live_rows"] == 28
    # elastic s13 (graviton exchange between opposite-helicity photons) and elastic s14 (D88) are pure beta^0
    b0 = {(tuple(r["config_all_out"]), r["channel"], r["branch"]) for r in d["rows"] if not (r["beta1"] or r["beta2"])}
    assert ((-1, -2, 1, 2), "s13", "square") in b0 and ((-1, -2, 1, 2), "s14", "angle") in b0


def test_inventory_record_matches_build():
    with open(os.path.join(HERE, "results", "a3b_g0b_pole_inventory.json"), "rb") as f:
        raw = f.read()
    assert strict_json.loads(raw.decode("utf-8")) == strict_json.loads(strict_json.dumps(I.build(), sort_keys=True))
    assert hashlib.sha256(raw).hexdigest() == "ca685381f705aa3aaaa9415a61d51e7114578f5d1dc9ba015a76e19f84e82bba"


def test_inventory_beta_vertex_order_mutant_fails(monkeypatch):
    """Mutation: calling the beta vertex without putting the photons first drops every beta photon-pole row."""
    monkeypatch.setattr(I, "beta_vertex", lambda sp, hels, l, lt: I.m3_beta_kit(tuple(hels), l, lt)
                        if sorted(sp) == ["g", "g", "h"] else mp.mpc(0))
    rows = _beta_rows(I.build(dps=40, seed=11))
    assert rows != BETA_ROWS and not any(r[1] != "s13" and r[4] for r in rows)


def _ang(v, i, j):
    return I.B.ang(v[i], v[j])


def _m_beta1(cfg, lam, lt):
    """Closed-form beta-linear amplitude of (-1,+2,-1,-2) (@argon #4250 audit form, beta = 1); the plus row by parity."""
    a, s = (lam, lt) if cfg == (-1, 2, -1, -2) else (lt, lam)
    s12, s13, s14 = (_ang(lam, 0, k) * _ang(lt, k, 0) for k in (1, 2, 3))
    return 2 * _ang(a, 0, 2) ** 2 * _ang(a, 0, 3) ** 2 * _ang(a, 2, 3) ** 2 * _ang(s, 1, 0) ** 2 * _ang(s, 1, 2) ** 2 \
        / (s12 * s13 * s14)


def _beta1_ratios(seed, cut_orders=None):
    """Closed-form residue / (beta-linear kit cut / ds/dz) on every live beta^1 row of the two graviton-pole
    configurations: s13 (graviton exchange) and s12, s14 (photon exchange)."""
    import random
    import contact_basis as CB
    import g0b_kin as K
    cut_orders = cut_orders or I.cut_orders
    B = I.B
    lam, lt = K.spinors_mp(*CB.kinematics(random.Random(seed)))
    out = {}
    for cfg in ((-1, 2, -1, -2), (1, -2, 1, 2)):
        for ch in ("s12", "s13", "s14"):
            (a, b), (c, _) = I.CHANNELS[ch]
            for br in ("square", "angle"):
                L, Lt, (lP, ltP) = I.branch_kinematics(lam, lt, ch, br)
                c1 = cut_orders(cfg, ch, L, Lt, lP, ltP)[1]
                if c1 == 0:
                    continue
                if br == "square":
                    z0, i, j, dsdz = -_ang(lt, a, b) / _ang(lt, c, b), a, c, _ang(lam, a, b) * _ang(lt, b, c)
                else:
                    z0, i, j, dsdz = _ang(lam, a, b) / _ang(lam, c, b), c, a, -_ang(lam, c, b) * _ang(lt, b, a)
                res = B.residue(lambda z: _m_beta1(cfg, *B.shift(lam, lt, i, j, z)), z0, abs(z0) * mp.mpf("1e-8"), N=8)
                out[(cfg, ch)] = res / (c1 / dsdz)
    return out


@pytest.mark.parametrize("seed", [11, 17, 23])
def test_beta1_cuts_come_from_one_rational_function(seed):
    """D91: the beta-linear cuts of the graviton pole (s13) and both photon poles (s12, s14), in both helicity rows, are
    residues of ONE closed-form amplitude with one common constant (|r/r_s13 - 1| < 1e-30 on all 6 rows; measured
    1.44e-32 at dps 40 and 1.70e-52 at dps 60, i.e. dps - 8 digits at circle radius 1e-8; D93 erratum to D91's
    2e-49, which was |Im r_s13|, @swift-pumice #4750). The s13 constant is what the engine graviton rows measure as c = +1 (D64-D87), so the engine
    beta^1 photon-pole runs are predicted to give c = +1 as well, with the same kit continuation."""
    mp.mp.dps = 40
    r = _beta1_ratios(seed)
    assert len(r) == 6
    for cfg in ((-1, 2, -1, -2), (1, -2, 1, 2)):
        ref = r[(cfg, "s13")]
        assert abs(abs(ref) - 1) < mp.mpf("1e-30")
        assert all(abs(r[(cfg, ch)] / ref - 1) < mp.mpf("1e-30") for ch in ("s12", "s14"))


def test_beta1_cross_channel_old_continuation_mutant_fails():
    """Mutation: continuing -P as (lam, -lt) flips the photon-exchange rows (i^-2h = -1) but not the graviton row."""
    def old(hels, channel, L, Lt, lP, ltP):
        (a, b), (c, d) = I.CHANNELS[channel]
        internal = "g" if sorted((I.SPECIES[a], I.SPECIES[b])) == ["g", "h"] else "h"
        c1 = mp.mpc(0)
        for h in ((1, -1) if internal == "g" else (2, -2)):
            spL, hL = [I.SPECIES[a], I.SPECIES[b], internal], [hels[a], hels[b], h]
            lL, tL = [L[a], L[b], lP], [Lt[a], Lt[b], [-x for x in ltP]]  # (lam, -lt): the pre-D77 continuation
            spR, hR = [I.SPECIES[c], I.SPECIES[d], internal], [hels[c], hels[d], -h]
            lR, tR = [L[c], L[d], lP], [Lt[c], Lt[d], ltP]
            c1 += (I.B.m3_safe(spL, hL, lL, tL) * I.beta_vertex(spR, hR, lR, tR)
                   + I.beta_vertex(spL, hL, lL, tL) * I.B.m3_safe(spR, hR, lR, tR))
        return mp.mpc(0), c1, mp.mpc(0)
    mp.mp.dps = 40
    r = _beta1_ratios(11, cut_orders=old)
    assert all(abs(r[(cfg, ch)] / r[(cfg, "s13")] + 1) < mp.mpf("1e-30")
               for cfg in ((-1, 2, -1, -2), (1, -2, 1, 2)) for ch in ("s12", "s14"))
