"""Fast tests for probe B (boxes): angular certificate, backward SM run, payload transport, checks."""
from __future__ import annotations

import contextlib
from fractions import Fraction
import hashlib
import importlib.util
import io
import json
import math
from pathlib import Path
import re
import sys

import numpy as np
import pytest

LANE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(LANE))

import angular as ang  # noqa: E402
import probe_b_boxes as pb  # noqa: E402
import sm_backward as smb  # noqa: E402


def _load(name: str, rel: str):
    spec = importlib.util.spec_from_file_location(name, LANE / rel)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def sweep():
    return _load("lane_test_sweep", "spark/sweep.py")


@pytest.fixture(scope="module")
def harvest():
    return _load("lane_test_harvest", "spark/harvest.py")


def _zero() -> dict:
    return {k: 0.0 for k in ang.QUARTIC_NAMES}


# ---------------------------------------------------------------------------
# angular certificate
# ---------------------------------------------------------------------------
def test_higgs_only_is_exact():
    c = _zero()
    c["lH"] = 0.13
    r = ang.certify(c, (True, False, False, False, False), n_random=8)
    assert r["lb"] <= 0.0325 <= r["ub"]
    assert r["ub"] - r["lb"] <= 1e-17


def _two_field_min(a: Fraction, b: Fraction, d: Fraction) -> Fraction:
    """min of (a u^2 + b u v + d v^2)/4 over u + v = 1, u, v >= 0 (exact)."""
    cands = [a / 4, d / 4]
    if a + d - b > 0:
        v = (2 * a - b) / (2 * (a + d - b))
        if 0 < v < 1:
            cands.append((a * (1 - v) ** 2 + b * (1 - v) * v + d * v * v) / 4)
    return min(cands)


@pytest.mark.parametrize("sign", [1.0, -1.0])
def test_higgs_singlet_closed_form(sign):
    c = _zero()
    c.update(lH=0.1261738, lS=5e-7, lHS=sign * math.sqrt(4 * 5e-7 * 0.05))
    exact = _two_field_min(Fraction(c["lH"]), Fraction(c["lHS"]), Fraction(c["lS"]))
    r = ang.certify(c, (True, True, False, False, False), n_random=16)
    assert Fraction(r["lb"]) <= exact <= Fraction(r["ub"])
    assert r["ub"] - r["lb"] <= 1e-12 * float(exact)


def test_aligned_doublet_closed_form():
    c = _zero()
    c.update(lH=0.13, lP1=0.05, lHP1_3=0.02, lHP1_4=-0.06)
    # aligned doublets: effective portal lHP1_3 + lHP1_4
    exact = _two_field_min(Fraction(0.13), Fraction(0.02) + Fraction(-0.06), Fraction(0.05))
    r = ang.certify(c, (True, False, False, True, False), n_random=32)
    assert Fraction(r["lb"]) <= exact <= Fraction(r["ub"])
    assert r["ub"] - r["lb"] <= 1e-9


def test_lower_bound_sound_on_random_points():
    rng = np.random.default_rng(7)
    for _ in range(6):
        c = {k: float(rng.uniform(-0.02, 0.02)) for k in ang.QUARTIC_NAMES}
        for k in ("lH", "lS", "lPQ", "lP1", "lP2"):
            c[k] = float(rng.uniform(0.05, 0.2))
        act = (True, True, True, True, True)
        r = ang.certify(c, act, seed=1, n_random=16, polish=False)
        assert r["lb"] <= r["ub"]
        x = rng.normal(size=(400, 15))
        x /= np.linalg.norm(x, axis=1)[:, None]
        sampled = min(ang.evaluate_v4(c, act, xi) for xi in x)
        assert r["lb"] <= sampled + 1e-15
        assert Fraction(r["ub"]) >= ang.exact_ratio(c, act, np.asarray(r["x_ub"])) - Fraction(1, 10 ** 30)


# ---------------------------------------------------------------------------
# backward SM run (boundary values quoted from the audited m_t matching: object under test)
# ---------------------------------------------------------------------------
BOUNDARY = {"g1": 0.46310103141508974, "g2": 0.6483514115539665, "g3": 1.1651599142857143,
            "yt": 0.9328588, "yb": 0.0156, "ytau": 0.01, "lam": 0.1261738}


def test_backward_sm_matches_targets():
    r = smb.run_backward(BOUNDARY, 172.57, knots=64)
    assert abs(r["g1_at_MZ"] / 0.46143244006275674 - 1) < 1e-9
    assert abs(r["g2_at_MZ"] / 0.6517365667352361 - 1) < 1e-9
    assert abs(r["lambda_H_at_MZ"] / 0.13973097726078693 - 1) < 1e-9
    assert r["min_lambda_H"] == pytest.approx(0.1261738, rel=1e-12)
    one = smb.run_backward(BOUNDARY, 172.57, knots=32, loops=1)
    assert abs(one["lambda_H_at_MZ"] - r["lambda_H_at_MZ"]) > 1e-5  # two-loop terms are live


# ---------------------------------------------------------------------------
# transport
# ---------------------------------------------------------------------------
def _log(sweep, objs: dict, exit_code: int = 0) -> str:
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        files = {name: sweep.send(name, obj) for name, obj in objs.items()}
    files = {k: {kk: v[kk] for kk in ("sha256", "bytes", "chunks")} for k, v in files.items()}
    return buf.getvalue() + "SUMMARY " + json.dumps({"exit_code": exit_code, "files": files,
                                                     "elapsed_s": 1.0}) + "\n"


def test_harvest_round_trip_and_tamper(sweep, harvest, tmp_path):
    objs = {n: {"rows": [{"x": i * 0.1, "s": "a" * (5000 * i)} for i in range(3)], "n": n}
            for n in harvest.EXPECTED}
    text = _log(sweep, objs)
    log = tmp_path / "run.log"
    log.write_text(text)
    tel = harvest.harvest(log, tmp_path / "out")
    assert "elapsed_s" not in tel
    for n, obj in objs.items():
        stored = tmp_path / "out" / harvest.stored_name(n)
        hex_text = stored.read_text()
        assert set(hex_text[:-1]) <= set("0123456789abcdef") and hex_text.endswith("\n")
        loaded, raw = harvest.load_stored(stored)
        assert loaded == obj and raw == harvest.canonical_bytes(obj)
        assert tel["files"][n]["stored"] == stored.name
        assert tel["files"][n]["file_sha256"] == hashlib.sha256(hex_text.encode()).hexdigest()
        assert not (tmp_path / "out" / n).exists()
    good = (tmp_path / "out" / harvest.stored_name(harvest.EXPECTED[0])).read_text()
    for broken in (good.upper(), good[:-1], good[:-3] + "\n", good[:-1] + "00\n"):
        with pytest.raises(Exception):
            harvest.decode_stored(broken)
    lines = text.splitlines()
    i = next(k for k, ln in enumerate(lines) if ln.startswith("DATA "))
    head, chunk = lines[i].rsplit(" ", 1)
    lines[i] = head + " " + ("A" if chunk[0] != "A" else "B") + chunk[1:]
    bad = tmp_path / "bad.log"
    bad.write_text("\n".join(lines) + "\n")
    with pytest.raises(Exception):
        harvest.harvest(bad, tmp_path / "out2")
    fail = tmp_path / "fail.log"
    fail.write_text(_log(sweep, objs, exit_code=3))
    with pytest.raises(ValueError):
        harvest.harvest(fail, tmp_path / "out3")


# ---------------------------------------------------------------------------
# threshold sequence and handoff checks
# ---------------------------------------------------------------------------
def _row(md: float, r_qd: float, m_phi1=None) -> dict:
    return {"m_phi1": m_phi1, "m_phi2": None, "flow_end_t": math.log(2.43536e18),
            "r4_row": {"M_D": md, "M_Q": md * r_qd}}


def test_expected_steps_orders_and_groups():
    P = pb.card()
    steps = pb.expected_steps(_row(1.7e8, 12.0), P)
    assert [k for s in steps for k, _ in s] == ["S", "D", "PHI1", "PHI2", "Q", "PQ"]
    deg = pb.expected_steps(_row(5e8, 1.0), P)
    assert ["D", "Q"] in [sorted(k for k, _ in s) for s in deg]


def _ev(kind, before, after, changed):
    return {"kind": kind, "ph_before": before, "ph_after": after, "changed": changed, "t": 0.0}


def test_handoff_flags_wrong_field_and_accepts_card():
    P = pb.card()
    row = _row(2.294e8, 12.0)
    b = [True, 0, 0, False, False, False]
    good = _ev("PHI1", b, [True, 0, 0, False, True, False],
               {"yu1_r": [0.0, 0.0015], "yn1_r": [0.0, 1e-4], "lP1": [0.0, 0.05]})
    assert pb.handoff_check(good, row, P)[0] == []
    swapped = _ev("PHI1", b, [True, 0, 0, False, True, False],
                  {"yu1_r": [0.0, 0.0015], "yn1_r": [0.0, 1e-4], "lP1": [0.0, 0.05], "d12": [0.0, 1e-7]})
    assert any("d12" in v for v in pb.handoff_check(swapped, row, P)[0])
    yb = 0.008459963254538056
    d_rot = _ev("D", b, [True, 2, 0, False, False, False],
                {"d11": [yb, math.hypot(yb, 1e-7)], "d12": [0.0, 1e-7]})
    assert pb.handoff_check(d_rot, row, P)[0] == []  # rotated basis: trace jump 2 y_mix^2
    assert pb.trace_jump_rel_err(d_rot, P) < 1e-5
    lit = pb.handoff_check(d_rot, row, P, literal=True)[0]
    assert lit and "d11" in lit[0]  # earlier literal reading, diagnostics only
    one_d = _ev("D", b, [True, 2, 0, False, False, False], {"d12": [0.0, 1e-7]})
    assert pb.handoff_check(one_d, row, P)[0]  # only y_mix^2: one D missing
    assert pb.handoff_check(one_d, row, P, literal=True)[0] == []
    d_wrong = _ev("D", b, [True, 2, 0, False, False, False],
                  {"d11": [yb, math.hypot(yb, 1e-7)], "d12": [0.0, 1e-7], "yt": [0.93, 0.94]})
    assert any("yt" in v for v in pb.handoff_check(d_wrong, row, P)[0])
    q_ok = _ev("Q", [True, 2, 0, False, True, True], [True, 2, 2, False, True, True],
               {"yQ": [0.0, math.sqrt(2.0) * 1e-7]})
    assert pb.handoff_check(q_ok, row, P)[0] == []
    q_bad = _ev("Q", [True, 2, 0, False, True, True], [True, 2, 2, False, True, True], {"yQ": [0.0, 1e-7]})
    assert pb.handoff_check(q_bad, row, P)[0]
    flags = _ev("PQ", b, [True, 2, 0, True, False, False], {"lPQ": [0.0, 0.1]})
    assert any("phase flags" in v for v in pb.handoff_check(flags, row, P)[0])


# ---------------------------------------------------------------------------
# hygiene of this lane's probe B files
# ---------------------------------------------------------------------------
MINE = ("angular.py", "sm_backward.py", "probe_b_boxes.py", "spark/sweep.py", "spark/run.sh",
        "spark/harvest.py", "tests/test_boxes.py", "results/parts/b_boxes.json",
        "results/parts/subs_F1_boxes.json")


def test_hygiene_of_owned_files():
    token = "".join(chr(c) for c in (111, 114, 120))
    lane_name = "-".join(("w26", "1r"))
    prefix = "ab0a" + "e252"
    abs_paths = ("/" + "Users/", "/" + "private/", "/var/" + "folders", "/" + "tmp/", "/" + "home/")
    ip = re.compile(r"\b(?:\d{1,3}\.){3}\d{1,3}\b")
    for rel in MINE:
        p = LANE / rel
        if not p.exists():
            assert rel.startswith("results/")  # written only from the real Spark payload
            continue
        text = p.read_text()
        low = text.lower()
        assert token not in low and token not in rel.lower(), rel
        assert lane_name not in low and prefix not in low, rel
        assert not any(a.lower() in low for a in abs_paths), rel
        assert not ip.search(text), rel
