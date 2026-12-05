"""D99: A3b G2 grade and verdict record, recomputed live from pinned inputs by the frozen rules, with mutants."""
import copy
import hashlib
import os
import sys

import pytest

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "a3b"))
import run_g2 as V  # noqa: E402
import strict_json  # noqa: E402

RECORD_SHA256 = "d946dd95b6f2ea6a2a6a9bb9f8317b05350f868430048fadfe8829d19766e606"


def _inputs():
    rec = {n: V.load_pinned(n, s) for n, s in V.PINNED.items()}
    rec["g0b"] = {ch: {s: V.load_pinned(f, sha) for s, (f, sha) in v.items()} for ch, v in V.G0B_DPS60.items()}
    return rec


def test_record_pinned_equals_live():
    with open(os.path.join(HERE, "results", "a3b_verdict.json"), "rb") as f:
        raw = f.read()
    assert hashlib.sha256(raw).hexdigest() == RECORD_SHA256
    stored = strict_json.loads(raw.decode())
    assert stored == V.build()
    assert stored["grades"] == {"G0": "PASS", "G1": "PASS", "G2": "FAIL", "G3": "OPEN"}
    assert stored["verdict"] == V.verdict_guarded.verdict("PASS", "PASS", "FAIL", "OPEN")


def _mutate(rec, mut):
    rec = copy.deepcopy(rec)
    g2 = rec["a3b_g2_preflight.json"]
    if mut == "corner_positive":
        g2["negative_enclosures"]["J5_m101_100_alpha_family"]["corners"]["30|1"] = "1/1000"
    elif mut == "corner_renamed":
        cs = g2["negative_enclosures"]["J5_m101_100_alpha_family"]["corners"]
        cs["29|1"] = cs.pop("30|1")
    elif mut == "ladder_value_positive":
        g2["negative_enclosures"]["J5_m1_alpha0"]["values"]["28.0033"] = "1/7"
    elif mut == "ladder_value_missing":
        g2["negative_enclosures"]["J5_m1_alpha0"]["values"].pop("29")
    elif mut == "kernel_row_false":
        g2["kernel_residue_rows"][0]["contribution_equals_minus_kernel"] = False
    elif mut == "g0b_seed_fail":
        rec["g0b"]["s14_control"][23]["pass_1e-20"] = False
    elif mut == "g0b_seed_missing":
        rec["g0b"]["beta1_photon"].pop(17)
    elif mut == "g0b_wrong_dps":
        rec["g0b"]["s13_graviton"][11]["dps"] = 40
    elif mut == "g1_open":
        rec["a3b_g1.json"]["G1_grade"] = "OPEN"
    return rec


@pytest.mark.parametrize("mut,grade_key,expect", [
    ("corner_positive", "G2", "OPEN"), ("corner_renamed", "G2", "OPEN"), ("ladder_value_positive", "G2", "OPEN"), ("ladder_value_missing", "G2", "OPEN"),
    ("kernel_row_false", "G2", "OPEN"), ("g0b_seed_fail", "G0", "OPEN"), ("g0b_seed_missing", "G0", "OPEN"),
    ("g0b_wrong_dps", "G0", "OPEN"), ("g1_open", "G1", "OPEN")])
def test_mutants_change_grade_and_verdict(mut, grade_key, expect):
    base = V.build(_inputs())
    d = V.build(_mutate(_inputs(), mut))
    assert d["grades"][grade_key] == expect
    assert d["verdict"] != base["verdict"]


def test_pinned_input_tamper_raises(tmp_path, monkeypatch):
    src = os.path.join(HERE, "results", "a3b_g2_preflight.json")
    dst = tmp_path / "a3b_g2_preflight.json"
    with open(src, "rb") as f:
        dst.write_bytes(f.read().replace(b'"30|1"', b'"30|1" ', 1))
    monkeypatch.setattr(V, "R", str(tmp_path))
    with pytest.raises(RuntimeError):
        V.load_pinned("a3b_g2_preflight.json", V.PINNED["a3b_g2_preflight.json"])
