"""D64: beta-split G0b graviton-pole record and the kit beta vertex used in the cuts."""
import os
import random
import sys

import mpmath as mp
import pytest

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


def test_graviton_pole_record_dps40():
    """D73 trend: dps 40, r = 1e-4. |c - 1| fell from 2.0e-19 (dps 30, r = 1e-5) to below the 25-digit display, so the
    D64 miss was working precision, not a circle systematic. D84 (@argon #4250 G0B-F02): with N = 8 points the discrete
    Fourier sum cancels orders r^1..r^7 exactly, so the circle error is O((r/rho)^8) aliasing; scaled from 2.0e-19 at
    r = 1e-5 it would be about 2e-11 at r = 1e-4 (the D73/D75 r^4 figure, 2e-15, understated the refutation by 1e4)."""
    import hashlib
    name = "a3b_g0b_beta_graviton_pole_dps40.json"
    with open(os.path.join(HERE, "results", name), "rb") as f:
        raw = f.read()
    assert hashlib.sha256(raw).hexdigest() == PP.PINNED_GRAVITON_SHA256[name]
    d = strict_json.loads(raw.decode("utf-8"))
    assert d["dps"] == 40 and d["circle_radius_rel"] == "1e-4" and d["pass_1e-20"] is True
    mp.mp.dps = 40
    for row in d["rows"]:
        assert abs(mp.mpf(row["c_real"]) - 1) < mp.mpf("1e-24") and abs(mp.mpf(row["c_imag"])) < mp.mpf("1e-40")
        assert mp.mpf(row["beta0_residue_rel"]) < mp.mpf("1e-35") and mp.mpf(row["beta2_residue_rel"]) < mp.mpf("1e-35")
    _, dps, c_mm, c_pp = PP.graviton_reference(name)
    g = PP.grade(r0=mp.mpf(1), lin=mp.mpf(0), quad=mp.mpf(1), c2=c_mm * c_pp, c_mm=c_mm, c_pp=c_pp)
    assert dps == 40 and all(g.values())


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


def test_photon_cut_matches_kit_amp4_residue():
    """D77: on the photon pole s12 = 0 the kit's own 4-point amplitude has residue cmin / (d<12>[21]/dz) (kit rule
    <ij>[ji] M4 -> sum M3 M3), engine-free; the old (lam, -lt) continuation gives -1 (mutation), and on the -P photon
    leg the two continuations differ by exactly i^(-2h) = -1."""
    import treekit as T
    mp.mp.dps = 40
    lam, lt = K.spinors_mp(*CB.kinematics(random.Random(11)))
    z0 = -B.ang(lt[1], lt[0]) / B.ang(lt[1], lt[2])

    def kin(z):
        return B.shift(lam, lt, 0, 2, z)
    L, Lt = kin(z0)
    lP, ltP = B.factor_square(L, Lt, 0, 1)
    dsdz = B.ang(lam[0], lam[1]) * B.ang(lt[1], lt[2])
    res = B.residue(lambda z: T.amp4(("g", "h", "g", "h"), PP.HELS, *kin(z)), z0, abs(z0) * mp.mpf("1e-6"), N=8)
    cmin, _ = PP.cuts(L, Lt, lP, ltP)
    assert abs(res / (cmin / dsdz) - 1) < mp.mpf("1e-30")  # 2.5e-35 measured (circle residue at dps 40)
    old = T.m3(["g", "h", "g"], [-1, -2, 1], [L[0], L[1], lP], [Lt[0], Lt[1], [-x for x in ltP]])
    new = T.m3(["g", "h", "g"], [-1, -2, 1], [L[0], L[1], [1j * x for x in lP]], [Lt[0], Lt[1], [1j * x for x in ltP]])
    assert old != 0 and abs(new / old + 1) < mp.mpf("1e-35")
    # same factor on the beta vertex's -P photon leg (@helix #3647), so a one-line edit of either cut line fails here
    bo = GP.m3_beta_kit((-1, -1, -2), [L[0], lP, L[1]], [Lt[0], [-x for x in ltP], Lt[1]])
    bn = GP.m3_beta_kit((-1, -1, -2), [L[0], [1j * x for x in lP], L[1]], [Lt[0], [1j * x for x in ltP], Lt[1]])
    assert bo != 0 and abs(bn / bo + 1) < mp.mpf("1e-35")
    lm_, mt = [1j * x for x in lP], [1j * x for x in ltP]
    cb = sum(GP.m3_beta_kit((PP.HELS[0], h, PP.HELS[1]), [L[0], lm_, L[1]], [Lt[0], mt, Lt[1]])
             * GP.m3_beta_kit((PP.HELS[2], -h, PP.HELS[3]), [L[2], lP, L[3]], [Lt[2], ltP, Lt[3]]) for h in (1, -1))
    _, cbeta = PP.cuts(L, Lt, lP, ltP)
    assert cb != 0 and abs(cbeta / cb - 1) < mp.mpf("1e-35")  # cuts() beta line uses the kit continuation too
    # kit_cut keeps the (lam, -lt) continuation, so it refuses an internal photon (@swift-pumice #3660)
    with pytest.raises(ValueError, match="internal photon"):
        B.kit_cut(("g", "h"), (-1, -2), (0, 1), ("g", "h"), (1, 2), (2, 3), "g", L, Lt, lP, ltP)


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
    with pytest.raises(ValueError, match="sha256"):
        PP.graviton_reference(name)


def test_photon_pole_binds_graviton_rows(tmp_path, monkeypatch):
    """@pumice #3151: scaling the rows by 2 and 1/2 (product kept) or adding a duplicate row is refused, both by the
    independent sha256 pin and, with a matching pin supplied, by the one-row-per-helicity check."""
    import hashlib
    name = "a3b_g0b_beta_graviton_pole.json"
    with open(os.path.join(HERE, "results", name), "rb") as f:
        raw = f.read()
    assert hashlib.sha256(raw).hexdigest() == PP.PINNED_GRAVITON_SHA256[name]
    d = strict_json.loads(raw.decode("utf-8"))
    scaled = strict_json.loads(raw.decode("utf-8"))
    for r, k in zip(scaled["rows"], ("2", "0.5")):
        r["c_real"] = mp.nstr(mp.mpf(r["c_real"]) * mp.mpf(k), 25)
    dup = strict_json.loads(raw.decode("utf-8"))
    bad_row = dict(d["rows"][0], c_real="-1.0")
    dup["rows"] = [bad_row] + dup["rows"]
    relabel = strict_json.loads(raw.decode("utf-8"))
    relabel["rows"][0]["config_all_out"] = [1, -2, 1, 2]
    (tmp_path / "results").mkdir()
    monkeypatch.setattr(PP, "HERE", str(tmp_path))
    mp.mp.dps = 30
    for rec, needle in ((scaled, None), (dup, "exactly one row"), (relabel, "configuration")):
        b = strict_json.dumps(rec, indent=1).encode("utf-8")
        (tmp_path / "results" / name).write_bytes(b)
        with pytest.raises(ValueError, match="sha256"):  # default pin refuses changed bytes
            PP.graviton_reference(name)
        if needle:  # even with a matching pin supplied, the row structure is refused
            with pytest.raises(ValueError, match=needle):
                PP.graviton_reference(name, expected_sha256=hashlib.sha256(b).hexdigest())
    with pytest.raises(ValueError, match="sha256"):  # an unpinned record name is refused
        (tmp_path / "results" / "other.json").write_bytes(raw)
        PP.graviton_reference("other.json")


def test_photon_pole_binds_record_before_engine(tmp_path, monkeypatch):
    """@pumice #3357: build() refuses a changed graviton record before the engine is constructed; the flags are
    sign-blind ((-1, -1, +1) passes), so the sign rests on the pinned rows."""
    name = "a3b_g0b_beta_graviton_pole.json"
    with open(os.path.join(HERE, "results", name), "rb") as f:
        raw = f.read()
    (tmp_path / "results").mkdir()
    (tmp_path / "results" / name).write_bytes(raw + b" ")
    monkeypatch.setattr(PP, "HERE", str(tmp_path))
    built = []
    monkeypatch.setattr(PP.M, "build", lambda: built.append(1) or (_ for _ in ()).throw(AssertionError("engine")))
    with pytest.raises(ValueError, match="sha256"):
        PP.build(dps=30, grav_record=name)
    assert built == []
    one = mp.mpf(1)
    assert all(PP.grade(r0=one, lin=mp.mpf(0), quad=one, c2=one, c_mm=-one, c_pp=-one).values())


def test_photon_pole_cli():
    """@swift-pumice #3162, @quartz #3171: the CLI selects dps, radius and graviton record; unpinned records refused."""
    assert PP.parse_args([]) == ({"dps": 30, "seed": 11, "rel_r": "1e-5",
                                  "grav_record": "a3b_g0b_beta_graviton_pole.json"}, "a3b_g0b_beta_photon_pole.json")
    kw, out = PP.parse_args(["40", "1e-4"])
    assert kw["dps"] == 40 and kw["rel_r"] == "1e-4" and out == "a3b_g0b_beta_photon_pole_dps40.json"
    for argv in (["40", "1e-4", "unpinned.json"], ["30", "1e-5", "a", "b"],
                 ["60", "1e-4", "a3b_g0b_beta_graviton_pole_dps40.json", "17", "x"]):
        with pytest.raises(SystemExit):
            PP.parse_args(argv)
    # D81: optional seed; seed 11 keeps the historical names, other seeds append _seed<S>
    kw, out = PP.parse_args(["60", "1e-4", "a3b_g0b_beta_graviton_pole_dps40.json", "17"])
    assert kw["seed"] == 17 and kw["dps"] == 60 and out == "a3b_g0b_beta_photon_pole_dps60_seed17.json"
    assert PP.parse_args(["40", "1e-4", "a3b_g0b_beta_graviton_pole_dps40.json", "11"])[1] == \
        "a3b_g0b_beta_photon_pole_dps40.json"


def test_graviton_pole_cli():
    """D81: [dps rel_r [seed]]; the historical seed-11 names are unchanged."""
    assert GP.parse_args([]) == ({"dps": 30, "seed": 11, "rel_r": "1e-5"}, "a3b_g0b_beta_graviton_pole.json")
    assert GP.parse_args(["40", "1e-4"])[1] == "a3b_g0b_beta_graviton_pole_dps40.json"
    kw, out = GP.parse_args(["60", "1e-4", "23"])
    assert kw == {"dps": 60, "seed": 23, "rel_r": "1e-4"} and out == "a3b_g0b_beta_graviton_pole_dps60_seed23.json"
    for argv in (["40"], ["40", "1e-4", "17", "x"], ["40", "abc"]):
        with pytest.raises((SystemExit, ValueError)):
            GP.parse_args(argv)


def test_photon_pole_grade_semantics():
    """@quartz #3079/#3088, @helix #3083/#3095, @basalt #3075: c2 is compared with c_mm c_pp (= beta_e^2 + beta_o^2),
    sign-neutral, with a unit-modulus guard; the photon pole is blind to rotations on the unit circle."""
    one, z = mp.mpf(1), mp.mpf(0)
    ok = dict(r0=one, lin=z, quad=one)
    for be, bo in ((1, 0), (-1, 0), (0, 1), (mp.mpf("0.6"), mp.mpf("0.8"))):  # parity-even, odd, mixed rotation
        c_pp, c_mm = mp.mpc(be, bo), mp.mpc(be, -bo)
        g = PP.grade(c2=c_mm * c_pp, c_mm=c_mm, c_pp=c_pp, **ok)
        assert g["pass_1e-20"] and g["c2_consistent_with_graviton_1e-18"]
    for bad in (mp.mpf(0), mp.mpf(17), mp.mpc(0, 1)):  # wrong modulus or imaginary c2 fail pass_1e-20
        assert not PP.grade(c2=bad, c_mm=one, c_pp=one, **ok)["pass_1e-20"]
    # a common phase c_mm = c_pp = i gives c_mm c_pp = -1: c2 = -1 is consistent, c2 = +1 is not
    i = mp.mpc(0, 1)
    assert PP.grade(c2=-one, c_mm=i, c_pp=i, **ok)["c2_consistent_with_graviton_1e-18"]
    assert not PP.grade(c2=one, c_mm=i, c_pp=i, **ok)["c2_consistent_with_graviton_1e-18"]
    assert not PP.grade(r0=one, lin=mp.mpf("1e-10"), quad=one, c2=one, c_mm=one, c_pp=one)["pass_1e-20"]
    # parity/reality flag: equal rows for parity-even, unequal for a parity-odd phase (photon pole still consistent)
    assert PP.grade(c2=one, c_mm=one, c_pp=one, **ok)["graviton_rows_equal_1e-18"]
    g = PP.grade(c2=one, c_mm=i, c_pp=-i, **ok)
    assert g["c2_consistent_with_graviton_1e-18"] and not g["graviton_rows_equal_1e-18"]
    assert g["graviton_rows_conjugate_1e-18"]  # parity-odd beta_o: conjugate but unequal rows


def test_photon_pole_common_phase_fails_conjugacy():
    """@pumice #3251, @helix #3259: (i, i, -1) and (-i, -i, -1) pass the first three flags but not conjugacy; only real
    equal rows pass all four. D64's rows pass conjugacy at 1.3e-19."""
    one, z, i = mp.mpf(1), mp.mpf(0), mp.mpc(0, 1)
    ok = dict(r0=one, lin=z, quad=one)
    flags = ("pass_1e-20", "c2_consistent_with_graviton_1e-18", "graviton_rows_equal_1e-18")
    for c in (i, -i):
        g = PP.grade(c2=-one, c_mm=c, c_pp=c, **ok)
        assert all(g[k] for k in flags) and not g["graviton_rows_conjugate_1e-18"]
    for c in (one, -one):
        assert all(PP.grade(c2=one, c_mm=c, c_pp=c, **ok).values())
    mp.mp.dps = 30
    _, _, c_mm, c_pp = PP.graviton_reference("a3b_g0b_beta_graviton_pole.json")
    assert PP.grade(c2=c_mm * c_pp, c_mm=c_mm, c_pp=c_pp, **ok)["graviton_rows_conjugate_1e-18"]
    assert abs(c_pp - mp.conj(c_mm)) < mp.mpf("2e-19")


PHOTON_POLE_RECORDS_SHA256 = {  # D79: post-D77 rerun, and the pre-D77 failure kept as produced
    "a3b_g0b_beta_photon_pole_dps40.json": "f23e56384634e3bddfc48250a1af2b25797f633d5b84b2aaf107f884e63671a7",
    "a3b_g0b_beta_photon_pole_dps40_pre_d77.json": "2981d7b26cf20f7d6c73cd83b225ca8fbd71a5686b3990d5236ac08e590eeb8f"}


def _photon_record(name):
    import hashlib
    with open(os.path.join(HERE, "results", name), "rb") as f:
        raw = f.read()
    assert hashlib.sha256(raw).hexdigest() == PHOTON_POLE_RECORDS_SHA256[name]
    return strict_json.loads(raw.decode("utf-8"))


def _regrade(d):
    mp.mp.dps = 40
    sha, dps, c_mm, c_pp = PP.graviton_reference(d["graviton_record"])  # independent pin, not the record's own field
    assert sha == d["graviton_record_sha256"] == PP.PINNED_GRAVITON_SHA256[d["graviton_record"]]
    assert dps == d["graviton_record_dps"] == 40
    return PP.grade(r0=1 - mp.mpf(d["beta0_ratio_minus_1_abs"]), lin=mp.mpf(d["beta_linear_rel"]), quad=mp.mpf(1),
                    c2=mp.mpc(d["c2_real"], d["c2_imag"]), c_mm=c_mm, c_pp=c_pp)


def test_photon_pole_record_dps40_after_d77():
    """D79: PASS after D77 (post-hoc convention fix), not a clean first pass; the first run's FAIL stays on record as
    pre_d77 and must still regrade as FAIL. Only the beta^0 ratio and c2 changed sign; beta-linear and |Im c2| agree."""
    d, old = _photon_record("a3b_g0b_beta_photon_pole_dps40.json"), _photon_record(
        "a3b_g0b_beta_photon_pole_dps40_pre_d77.json")
    flags = ("pass_1e-20", "c2_consistent_with_graviton_1e-18", "graviton_rows_equal_1e-18",
             "graviton_rows_conjugate_1e-18")
    assert d["dps"] == 40 and d["circle_radius_rel"] == "1e-4" and d["config_all_out"] == [-1, -2, 1, 2]
    assert mp.mpf(d["beta0_ratio_minus_1_abs"]) < mp.mpf("1e-30") and mp.mpf(d["c2_minus_c_mm_c_pp_abs"]) < mp.mpf("1e-30")
    assert mp.mpf(d["c2_real"]) == 1 and abs(mp.mpf(d["c2_imag"])) < mp.mpf("1e-40")
    g = _regrade(d)
    assert all(g[k] for k in flags) and all(d[k] is True for k in flags)
    assert mp.mpf(old["c2_real"]) == -1 and mp.mpf(old["beta0_ratio_minus_1_abs"]) == 2
    g_old = _regrade(old)
    assert not g_old["pass_1e-20"] and not g_old["c2_consistent_with_graviton_1e-18"]
    assert old["pass_1e-20"] is False and old["c2_consistent_with_graviton_1e-18"] is False
    assert old["beta_linear_rel"] == d["beta_linear_rel"] and old["c2_imag"] == d["c2_imag"].lstrip("-")


PHOTON_DPS60_SHA256 = {11: "2be70c85f74e235d9cd77250d584d92aae4614d5bbb4839d9484ab190292d416",  # D95
                       17: "9d5c3b5bb83bbd83b36ab6e74fb6465828b2288980efa2ffdffc3fa391cb8cb3",  # D95
                       23: "aae562e61017b731d9c52d8b5e8b1237b2493772ade2bd3bd4d7dda59930ab21"}  # D95


def test_photon_pole_records_dps60():
    """D95: elastic s12 photon pole at 60 digits per seed, bound to the D73 dps-40 graviton record (independent pin)
    and regraded here from the printed fields. Refs (k+1)%4 put two linear photon denominators at z0 (@argon #5066,
    @helix #5083), about 8 digits at r = 1e-4, so the residuals sit near 1e-55, far inside 1e-20."""
    import hashlib
    for seed, sha in PHOTON_DPS60_SHA256.items():
        name = "a3b_g0b_beta_photon_pole_dps60.json" if seed == 11 else f"a3b_g0b_beta_photon_pole_dps60_seed{seed}.json"
        with open(os.path.join(HERE, "results", name), "rb") as f:
            raw = f.read()
        assert hashlib.sha256(raw).hexdigest() == sha
        d = strict_json.loads(raw.decode("utf-8"))
        assert d["dps"] == 60 and d["seed"] == seed and d["circle_radius_rel"] == "1e-4"
        assert d["config_all_out"] == [-1, -2, 1, 2] and d["pass_1e-20"] is True
        assert mp.mpf(d["beta0_ratio_minus_1_abs"]) < mp.mpf("1e-50") and mp.mpf(d["beta_linear_rel"]) < mp.mpf("1e-50")
        assert mp.mpf(d["c2_real"]) == 1 and abs(mp.mpf(d["c2_imag"])) < mp.mpf("1e-50")
        g = _regrade(d)
        assert g["pass_1e-20"] and g["c2_consistent_with_graviton_1e-18"]
        assert g["graviton_rows_equal_1e-18"] and g["graviton_rows_conjugate_1e-18"]


def test_photon_pole_records_dps60_sign_flip_fails():
    """Mutation: the same record with c2 = -1. pass_1e-20 is sign-blind by design (modulus guard |c2| = 1, @pumice
    #3357), so the flip must be caught by c2 = c_mm c_pp against the pinned graviton rows, which test_photon_pole_records_
    dps60 requires; a beta0 ratio of -1 must fail pass_1e-20 itself."""
    with open(os.path.join(HERE, "results", "a3b_g0b_beta_photon_pole_dps60.json"), "rb") as f:
        d = strict_json.loads(f.read().decode("utf-8"))
    flipped = dict(d, c2_real="-1.0")
    g = _regrade(flipped)
    assert g["pass_1e-20"] and not g["c2_consistent_with_graviton_1e-18"]
    assert not _regrade(dict(d, beta0_ratio_minus_1_abs="2"))["pass_1e-20"]


def _graviton_record_strict_pass(d):
    """D84: regrade a stored graviton record with the signed rule (every row c = +1 to 1e-20), from its printed fields."""
    mp.mp.dps = max(40, int(d["dps"]))
    cs = [mp.mpc(mp.mpf(r["c_real"]), mp.mpf(r["c_imag"])) for r in d["rows"]]
    worst = max(max(mp.mpf(r["beta0_residue_rel"]), mp.mpf(r["beta2_residue_rel"])) for r in d["rows"])
    return GP.rows_pass(cs, worst, mp.mpf(10) ** -20)


def test_graviton_rows_pass_is_signed_and_phase_checked():
    """D84 (@argon #4250 G0B-F01): (-1, -1) and (i, i) share a unit modulus but fail; only (+1, +1) passes. D86 (@helix
    #4305): the 1e-19 cases need dps >= 20 (at the default 15 digits 1 + 1e-19 == 1), so the precision is set here."""
    mp.mp.dps = 30
    one, z, i, tol = mp.mpf(1), mp.mpf(0), mp.mpc(0, 1), mp.mpf(10) ** -20
    assert one + mp.mpf("1e-19") != one
    assert GP.rows_pass([one, one], z, tol) and not GP.rows_pass([], z, tol)
    for cs in ([-one, -one], [i, i], [-i, -i], [one, -one], [one, one + mp.mpf("1e-19")]):
        assert not GP.rows_pass(cs, z, tol), cs
    assert not GP.rows_pass([one, one], mp.mpf("1e-19"), tol)
    for name, expect in (("a3b_g0b_beta_graviton_pole.json", False), ("a3b_g0b_beta_graviton_pole_dps40.json", True)):
        with open(os.path.join(HERE, "results", name)) as f:
            d = strict_json.load(f)
        assert _graviton_record_strict_pass(d) is expect and d["pass_1e-20"] is expect  # D64 miss, D73 pass unchanged


GRAVITON_DPS60_SHA256 = {11: "d145d557a389a02e5b8a3478f65b0d8c666ff648e0d25184573f660e2c2a0dd8",  # D87
                         17: "e8200faea868ddcc9258aaa92f57e68bc0ec52def8e20b71babb0ec4e2bb3bf8",  # D92
                         23: "1750862e32c33174ffab9a6116e201acce9206132ccebe312721dccadd1797c6"}  # D94


def test_graviton_pole_records_dps60():
    """D87: frozen G0b rule (1e-20 at 60 digits) per seed. The seed-11 run loaded the pre-D84 modulus-only rule, so each
    record is also regraded here with the signed D84 rule from its printed rows; printed 25-digit c_real and 5-digit
    c_imag resolve far below the 1e-20 tolerance."""
    import hashlib
    for seed, sha in GRAVITON_DPS60_SHA256.items():
        name = GP.record_name("a3b_g0b_beta_graviton_pole", 60, seed)
        with open(os.path.join(HERE, "results", name), "rb") as f:
            raw = f.read()
        assert hashlib.sha256(raw).hexdigest() == sha
        d = strict_json.loads(raw.decode("utf-8"))
        assert d["dps"] == 60 and d["seed"] == seed and d["circle_radius_rel"] == "1e-4" and d["pass_1e-20"] is True
        assert [r["config_all_out"] for r in d["rows"]] == [[-1, 2, -1, -2], [1, -2, 1, 2]]
        mp.mp.dps = 60
        for r in d["rows"]:
            assert abs(mp.mpf(r["c_real"]) - 1) < mp.mpf("1e-24") and abs(mp.mpf(r["c_imag"])) < mp.mpf("1e-50")
            assert mp.mpf(r["beta0_residue_rel"]) < mp.mpf("1e-50") and mp.mpf(r["beta2_residue_rel"]) < mp.mpf("1e-50")
        assert _graviton_record_strict_pass(d) is True
