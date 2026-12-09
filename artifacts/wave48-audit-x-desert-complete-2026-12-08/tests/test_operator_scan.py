"""Tests for the W48-XDESERT Probe 2c operator scan and Lean certificate."""
from __future__ import annotations

import sys

sys.dont_write_bytecode = True

import hashlib  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import re  # noqa: E402
import subprocess  # noqa: E402
from pathlib import Path  # noqa: E402

import pytest  # noqa: E402

LANE = Path(__file__).resolve().parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import operator_scan as ops  # noqa: E402
import verify_lean as vl  # noqa: E402

SCAN_JSON = LANE / "results" / "operator_scan.json"
LEAN_JSON = LANE / "results" / "lean_status.json"
OWN_FILES = [
    "operator_scan.py",
    "verify_lean.py",
    "results/operator_scan.json",
    "results/lean_status.json",
    "tests/test_operator_scan.py",
    "lean/XDesertSelection.lean",
    "notes/operator_scan.md",
]
FREEZE = "4f154ff0d6e347bba67938bbdc778b3a2897d23a"


def _read(p: Path) -> str:
    with open(p, encoding="utf-8") as fh:
        return fh.read()


def _load(p: Path) -> dict:
    return json.loads(_read(p))


@pytest.fixture(scope="session", autouse=True)
def _no_bytecode():
    yield
    for d in [LANE / "__pycache__", LANE / "tests" / "__pycache__"]:
        if d.is_dir():
            for f in d.iterdir():
                f.unlink()
            d.rmdir()


@pytest.fixture(scope="module")
def scan() -> dict:
    return _load(SCAN_JSON)


@pytest.fixture(scope="module")
def lean() -> dict:
    return _load(LEAN_JSON)


# --------------------------------------------------------------------------- scan
def test_json_matches_fresh_recompute():
    assert ops.dumps(ops.build()) == _read(SCAN_JSON)


def test_w47_counts_reproduced(scan):
    rep = scan["w47_counts_reproduced"]
    want = {"total_recorded_dim4_to_9": 631, "U1xZ3_dB_nonzero": 0, "Z3_dB_pm1": 86,
            "Z3_dB_pm1_postvev_dim6": 20, "U1_dB_pm1_uv_dim6": 6}
    for k, v in want.items():
        assert rep[k]["w47_value"] == v
        assert rep[k]["w48_value_w47_convention"] == v
        assert rep[k]["reproduced"] is True
    assert scan["dim9_w47_convention"]["Z3_dB_pm1_postvev_dim6_by_uv_dim"] == {"7": 10, "8": 10}
    assert rep["Z3_dB_pm1_postvev_dim6"]["all_twenty_are_uv_dim7"] is False
    assert rep["total_recorded_dim4_to_9"]["w48_value_gate_convention"] == 514
    assert rep["Z3_dB_pm1"]["w48_value_gate_convention"] == 64


def _naive_dim9_w47():
    """Second enumerator: recurse over all 8 signed counts (no H solving)."""
    w2 = (3, 3, 3, 3, 3, 3, 2, 2)
    out = [0, 0]

    def visit(c):
        nf = sum(abs(x) for x in c[:6])
        if not any(c) or nf % 2:
            return
        dim = (3 * nf) // 2 + abs(c[6]) + abs(c[7])
        if dim < 4 or dim > 9:
            return
        if sum(x * y for x, y in zip(c, ops.Y6)) != 0:
            return
        b3 = sum(x * y for x, y in zip(c, ops.B3))
        if b3 % 3 or (abs(c[0]) + abs(c[3]) + abs(c[6])) % 2:
            return
        if next(x for x in c if x) < 0:
            return
        dL = sum(x * y for x, y in zip(c, ops.LT))
        dB = b3 // 3
        if not (dB != 0 or dL - 2 * c[7] != 0 or c[7] != 0):
            return
        out[0] += 1
        if dL % 3 == 0 and abs(dB) == 1:
            out[1] += 1

    def rec(i, rem, c):
        if i == 8:
            visit(c)
            return
        k = rem // w2[i]
        for x in range(-k, k + 1):
            rec(i + 1, rem - abs(x) * w2[i], c + (x,))

    rec(0, 18, ())
    return tuple(out)


def test_naive_enumerator_agrees():
    assert _naive_dim9_w47() == (631, 86)


def test_witnesses(scan):
    w1 = scan["witnesses"]["w16_sigdag_ucdcdc3_nuc"]
    w2 = scan["witnesses"]["w17_sigdag_ucdcdc3_Ldag_Hdag"]
    for w in (w1, w2):
        assert w["gauge_ok"] and w["fermion_count_even"] and w["selection_ok_U1xZ3_and_Z6xZ3"]
        assert w["dB"] == -3 and w["dL_tot"] == -3
    assert w1["passes_all_at_stated_dim"] is True
    assert w1["uv_dim_gate_rule"] == 16 and w1["postvev_dim_gate_rule"] == 15
    assert (w2["n_left"], w2["n_right"]) == (9, 1)
    assert w2["needs_one_derivative_gate_rule"] is True
    assert w2["uv_dim_gate_rule"] == 18 and w2["postvev_dim_gate_rule"] == 17
    assert w2["passes_all_at_stated_dim"] is False


def test_f2_conditions(scan):
    f2 = scan["f2_conditions"]
    for k in ("N1_no_dB1_U1xZ3_any_dim", "N2_sigma_nucnuc_dim4_allowed",
              "N2_weinberg_postvev_dim5_allowed", "N2_no_dB12_le15_both_regimes"):
        assert f2[k] is True
    for r in ("U1xZ3", "Z6xZ3"):
        R = scan["full_scan_gate"]["regimes"][r]
        assert R["count_dB_pm1"] == 0 and R["count_dB_pm2"] == 0
        assert set(R["min_uv_dim_by_abs_dB"]) == {"0", "3"}


def test_first_dB3_and_z6(scan):
    for r in ops.REGIMES:
        assert scan["first_dB3_dims"][r] == {"uv_dim": 16, "postvev_dim": 15}
    z6 = scan["z6_only_first_dim"]
    assert z6["any_content_uv_dim"] == 3 and z6["any_content_ops"] == ["sig^3"]
    assert z6["dB_nonzero_uv_dim"] == 17 and z6["dB_nonzero_postvev_dim"] == 15
    assert z6["w47_convention_dB_nonzero_uv_dim"] == 16
    sm = scan["sm_only_no_nuc_U1xZ3_dB3"]
    assert sm["min_uv_dim"] == 16 and sm["min_postvev_dim"] == 15
    assert "uc^4 dc^5 ec sig^dag" in sm["min_postvev_ops"]


def test_a8_and_sigma3(scan):
    a8 = scan["a8"]
    assert a8["cond_counts"] is False
    assert a8["cond_witness"] is True
    assert a8["cond_z6_dB12_le15"] is False
    assert a8["fired"] is True and a8["fired_by"] == ["cond_witness"]
    s3 = scan["sigma3_answer"]
    assert s3["answer"] == "NO"
    assert s3["z6xz3_count_dB_pm1_through_dim17"] == 0
    assert s3["z6xz3_count_dB_pm2_through_dim17"] == 0


def test_selection_rule_brute_force():
    # Delta B in {+-1, +-2} never passes Z6xZ3 or U1xZ3 for any |Delta L| <= 60.
    for b in (-2, -1, 1, 2):
        for l in range(-60, 61):
            assert not ops.regime_allowed("Z6xZ3", b, l)
            assert not ops.regime_allowed("U1xZ3", b, l)


def test_majorana_perturbativity_arithmetic():
    sigma, m3 = 3e11, 3e12
    for k in (1.0, math.sqrt(2.0), 2.0):
        y2 = (m3 / (k * sigma)) ** 2
        assert y2 > 4 * math.pi


# --------------------------------------------------------------------------- Lean
def test_lean_status_record(lean):
    assert lean["lean_version"] == "4.36.0"
    assert lean["theorems"] == 18
    assert lean["sorry"] == 0 and lean["warnings"] == 0 and lean["import_statements"] == 0
    assert lean["axiom_declarations"] == 0
    assert lean["mutations_total"] >= 12
    assert lean["mutations_killed"] == lean["mutations_total"]
    assert lean["all_mutations_rejected"] is True
    assert lean["axioms_within_standard"] is True
    assert set(lean["axioms"]) == set(lean["theorem_names"])
    with open(LANE / "lean" / "XDesertSelection.lean", "rb") as fh:
        assert hashlib.sha256(fh.read()).hexdigest() == lean["file_sha256"]
    assert [m[0] for m in vl.MUTATIONS] == [m["label"] for m in lean["mutations"]]


def test_lean_compiles_clean():
    binary = vl.find_lean()
    src = _read(LANE / "lean" / "XDesertSelection.lean")
    r = vl.run_lean(binary, src)
    assert r.returncode == 0
    assert "warning" not in r.stdout + r.stderr
    assert "error" not in r.stdout + r.stderr
    assert vl.theorem_names(src) == _load(LEAN_JSON)["theorem_names"]


def test_mutation_strings_unique():
    src = _read(LANE / "lean" / "XDesertSelection.lean")
    for label, old, _new in vl.MUTATIONS:
        assert src.count(old) == 1, label


# --------------------------------------------------------------------------- hygiene
def test_no_w47_imports():
    for f in ("operator_scan.py", "verify_lean.py", "tests/test_operator_scan.py"):
        text = _read(LANE / f)
        assert "wave" + "47" not in text
        assert not re.search(r"^\s*(from|import)\s+(pillar_c\d|rge_core|reproduce)\b", text, re.M)


def test_hygiene_files():
    banned = "".join(map(chr, (111, 114, 120)))
    timing = re.compile(r"(runtime|elapsed|seconds|wall_?time|timestamp)", re.I)
    for f in OWN_FILES:
        p = LANE / f
        assert p.is_file(), f
        assert banned not in f.lower()
        with open(p, "rb") as fh:
            raw = fh.read()
        assert banned.encode() not in raw.lower(), f
        assert b"/" + b"Users/" not in raw, f
        if f.endswith(".json"):
            text = raw.decode("utf-8")
            obj = json.loads(text, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))
            assert json.dumps(obj, sort_keys=True, indent=1, allow_nan=False) + "\n" == text
            for key in re.findall(r'"([^"]+)":', text):
                assert not timing.search(key), key


def test_frozen_gate_files_untouched():
    top = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=LANE, text=True,
                         capture_output=True)
    if top.returncode != 0:
        pytest.fail("not a git checkout")
    rel = LANE.relative_to(Path(top.stdout.strip()))
    paths = [str(rel / f) for f in ("design_gate.json", "verdict.py", "tests/test_gate.py")]
    r = subprocess.run(["git", "diff", "--quiet", FREEZE, "--", *paths], cwd=top.stdout.strip())
    assert r.returncode == 0
