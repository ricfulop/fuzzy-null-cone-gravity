"""D92: beta-linear photon poles s12, s14 of the graviton-pole configurations; engine-free checks plus one engine point."""
import os
import random
import sys

import mpmath as mp
import pytest

import contact_basis as CB
import g0b_bcfw as B
import g0b_kin as K

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "a3b"))
import g0b_beta1_photon_poles as P  # noqa: E402
import g0b_pole_inventory as I  # noqa: E402


def _spinors(seed):
    return K.spinors_mp(*CB.kinematics(random.Random(seed)))


def test_rows_are_the_open_inventory_rows():
    """The four rows are exactly the live beta^1 photon-pole rows of the two graviton-pole configurations (D89)."""
    mp.mp.dps = 40
    d = I.build(dps=40, seed=11)
    want = {(tuple(r["config_all_out"]), r["channel"], r["branch"]) for r in d["rows"]
            if r["beta1"] and r["channel"] != "s13" and tuple(r["config_all_out"]) in ((-1, 2, -1, -2), (1, -2, 1, 2))}
    assert {(h, ch, br) for _, h, ch, br in P.ROWS} == want and len(want) == 4


@pytest.mark.parametrize("seed", [11, 17, 23])
def test_pole_shift_reaches_the_branch_and_refs_are_z_independent(seed):
    """pole() lands on the live bracket zero with the same kinematics as the inventory, ds/dz is the derivative of
    s_ab(z) (finite difference), and the k + 2 ref denominators are nonzero and constant along the shift."""
    mp.mp.dps = 40
    lam, lt = _spinors(seed)
    for _, hels, ch, br in P.ROWS:
        (a, b), _ = I.CHANNELS[ch]
        z0, kin, dsdz = P.pole(lam, lt, ch, br)
        L, Lt = kin(z0)
        L2, Lt2, _ = I.branch_kinematics(lam, lt, ch, br)
        assert max(abs(x - y) for u, v in zip(L + Lt, L2 + Lt2) for x, y in zip(u, v)) < mp.mpf("1e-35")
        bracket = B.ang(L[a], L[b]) if br == "angle" else B.ang(Lt[a], Lt[b])
        assert abs(bracket) < mp.mpf("1e-35")

        def s(z):
            x, y = kin(z)
            return B.ang(x[a], x[b]) * B.ang(y[b], y[a])
        h = abs(z0) * mp.mpf("1e-12")
        assert abs((s(z0 + h) - s(z0 - h)) / (2 * h) / dsdz - 1) < mp.mpf("1e-20")
        d0 = P.ref_denominators(hels, L, Lt, P.refs(L, Lt))
        x, y = kin(z0 * (1 + mp.mpf("1e-3") * mp.expjpi(mp.mpf("0.3"))))
        d1 = P.ref_denominators(hels, x, y, P.refs(x, y))
        assert min(d0) > mp.mpf("1e-3") and max(abs(p - q) for p, q in zip(d0, d1)) < mp.mpf("1e-30") * max(d0)


def test_beta1_photon_cut_is_live_and_beta_free_parts_vanish():
    mp.mp.dps = 40
    lam, lt = _spinors(11)
    for _, hels, ch, br in P.ROWS:
        L, Lt, (lP, ltP) = I.branch_kinematics(lam, lt, ch, br)
        c0, c1, c2 = I.cut_orders(hels, ch, L, Lt, lP, ltP)
        assert c0 == 0 and c2 == 0 and abs(c1) > 0


def test_cli():
    assert P.parse_args([]) == ({"dps": 30, "seed": 11, "rel_r": "1e-5"}, "a3b_g0b_beta1_photon_poles.json")
    assert P.parse_args(["60", "1e-4", "23"]) == ({"dps": 60, "seed": 23, "rel_r": "1e-4"},
                                                   "a3b_g0b_beta1_photon_poles_dps60_seed23.json")
    with pytest.raises(SystemExit):
        P.parse_args(["60", "1e-4", "23", "x"])


def test_engine_point_precision_dps30_vs_dps80():
    """One engine evaluation on the minus-row s12 circle (seed 11, beta = 1, rel_r = 1e-5) at dps 30 agrees with dps 80
    to <= 1e-22 relative with the k + 2 refs, so spurious reference poles cannot eat the 1e-20 budget (@helix #4614)."""
    import compton_feynman_mp as M
    _, hels, ch, br = P.ROWS[0]

    def point(dps):
        mp.mp.dps = dps
        E, _ = M.build()
        mp.mp.dps = dps
        E.BETA = mp.mpf(1)
        lam, lt = _spinors(11)
        z0, kin, _ = P.pole(lam, lt, ch, br)
        a, t = kin(z0 + abs(z0) * mp.mpf("1e-5") * mp.expjpi(mp.mpf("0.25")))
        return E.amplitude_ext(B.externals(I.SPECIES, hels, a, t, P.refs(a, t)))
    lo, hi = point(30), point(80)
    assert abs(lo - hi) / abs(hi) < mp.mpf("1e-22")


BETA1_RECORDS_SHA256 = {  # D97: engine runs (dps, seed) -> sha256
    (30, 11): "2ba80f6de6ce053a5cfaf46f473bed5ea3b0ad0bfac72dc0d1b1035c63a60b94",
    (60, 11): "7f5f7cae8a5936c11aecd5e89faa9a402c320aff9a81d4b076237cffc62701a0",
    (60, 17): "bffb890f1ace9b9009fe7f067baa5bc2f9e22499f29bb02ea840c9ce791abc33",
    (60, 23): "c0d4960b1afcacd561b26cc5933763784a37d2c53c47884992f856ea3b6623ae"}


def _regrade_beta1(d):
    """Regrade a stored record from its printed fields with the signed D84 rule (every row c = +1, beta^0 and beta^2
    residues below tol relative to the beta-linear residue), via the producer's own rows_pass."""
    mp.mp.dps = max(40, int(d["dps"]))
    cs = [mp.mpc(mp.mpf(r["c_real"]), mp.mpf(r["c_imag"])) for r in d["rows"]]
    worst = max((max(mp.mpf(r["beta0_residue_rel"]), mp.mpf(r["beta2_residue_rel"])) for r in d["rows"]),
                default=mp.mpf(0))  # an empty record fails closed through rows_pass (empty cs)
    return P.rows_pass(cs, worst, mp.mpf(10) ** -20)


def test_beta1_engine_records():
    """D97: stored engine runs give signed c = +1 on all four D89 rows (the D91 prediction, fixed before the run), with
    the rows in ROWS order; a sign flip, a 1e-19 offset, a beta^2 leak or a dropped row must fail the regrade."""
    import hashlib
    import strict_json
    for (dps, seed), sha in BETA1_RECORDS_SHA256.items():
        name = P.parse_args([str(dps), "1e-5", str(seed)])[1]
        with open(os.path.join(HERE, "results", name), "rb") as f:
            raw = f.read()
        assert hashlib.sha256(raw).hexdigest() == sha
        d = strict_json.loads(raw.decode("utf-8"))
        assert d["dps"] == dps and d["seed"] == seed and d["pass_1e-20"] is True
        def keys(rows):
            return [(r["name"], tuple(r["config_all_out"]), r["channel"], r["branch"]) for r in rows]
        assert keys(d["rows"]) == [(n, h, c, b) for n, h, c, b in P.ROWS]
        assert keys(d["rows"][::-1]) != keys(d["rows"])  # reversed rows fail the order check (@swift-boron #6359)
        assert _regrade_beta1(d) is True
        flip = [dict(r) for r in d["rows"]]
        flip[2]["c_real"] = "-" + flip[2]["c_real"]
        assert _regrade_beta1(dict(d, rows=flip)) is False
        off = [dict(r) for r in d["rows"]]
        off[0]["c_real"] = "1.0000000000000000001"
        assert _regrade_beta1(dict(d, rows=off)) is False
        leak = [dict(r) for r in d["rows"]]
        leak[1]["beta2_residue_rel"] = "1e-19"
        assert _regrade_beta1(dict(d, rows=leak)) is False
        assert _regrade_beta1(dict(d, rows=[])) is False
        imag = [dict(r) for r in d["rows"]]
        imag[3]["c_imag"] = "1e-19"  # @swift-boron #6359
        assert _regrade_beta1(dict(d, rows=imag)) is False
        b0 = [dict(r) for r in d["rows"]]
        b0[2]["beta0_residue_rel"] = "1e-19"
        assert _regrade_beta1(dict(d, rows=b0)) is False
