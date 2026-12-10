"""Lean certificate tests for W51-HORIZON-5PT-R3 (skipped only when no Lean 4.36.0 binary is found)."""
import json
from fractions import Fraction
from pathlib import Path
import re
import sys

sys.dont_write_bytecode = True
LANE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(LANE))

import pytest  # noqa: E402

import lean_check  # noqa: E402
import lean_gen  # noqa: E402

LEAN = lean_check.find_lean()
needs_lean = pytest.mark.skipif(LEAN is None, reason="Lean 4.36.0 binary not found (set LEAN or put lean on PATH)")
SYNTHETIC = LANE / "tests" / "lean_synthetic_evidence.json"
DELIVERABLES = ["lean/Wave51R3.lean", "lean/Wave51R3Data.lean", "lean_gen.py", "lean_check.py", "tests/test_lean.py",
                "results/lean.json", "tests/lean_synthetic_evidence.json"]


def test_brackets_are_outward_and_tight():
    for x in (6.6347206886739e-05, 2.5107444654245875e-13, 0.26794919237914905, 1.9965, -0.4, 2.01):
        lo, hi = lean_gen.bracket(x)
        exact = Fraction(x)
        assert lo <= exact <= hi
        assert hi - lo <= Fraction(3, 10 ** 12) * abs(exact)


def test_python_mirror_matches_window_constants():
    # The Lean window [3732132, 4287093] / 10^6 sits inside [2^1.9, 2^2.1] and is the sharpest 7-digit choice.
    assert 2 ** 19 * 10 ** 60 <= 3732132 ** 10 and 3732131 ** 10 < 2 ** 19 * 10 ** 60
    assert 4287093 ** 10 <= 2 ** 21 * 10 ** 60 < 4287094 ** 10
    assert lean_gen.WIN_LO == Fraction(3732132, 10 ** 6) and lean_gen.WIN_HI == Fraction(4287093, 10 ** 6)


def test_data_file_reproduces_from_its_recorded_source(tmp_path):
    text = (LANE / "lean" / "Wave51R3Data.lean").read_text(encoding="utf-8")
    header = lean_check.data_header(text)
    source = LANE / header["source"]
    if not source.is_file():
        pytest.skip("recorded data source is not in this lane folder")
    out = tmp_path / "Data.lean"
    info = lean_gen.generate(source, out)
    assert info["sha256"] == header["sha256"]
    assert out.read_text(encoding="utf-8") == text


def tampered_packet():
    data = json.loads(SYNTHETIC.read_text(encoding="utf-8"))
    four = data["h2"]["four"]["fixed"]
    four[2]["blocks"][1]["exact"] = [["1/4", "1/2"], ["1/2", "1/20"]]
    four[3]["blocks"][4]["exact"] = [["1", "1", "0"], ["1", "1", "1"], ["0", "1", "1"]]
    row = data["h2"]["regge"]["rows"][3]
    row["alpha"], row["local_slopes"] = 2.01, [1.9, 2.0, 2.01]
    data["h1"]["rotation"][7]["comm_defect"] *= 2
    data["h2"]["five"]["checks"]["collinear"]["hhh_gg"]["smeared"][2] = 1e-3
    return data


def test_tampered_packet_generates_failing_outcomes(tmp_path):
    src = tmp_path / "tampered.json"
    src.write_text(json.dumps(tampered_packet()), encoding="utf-8")
    out = tmp_path / "Data.lean"
    info = lean_gen.generate(src, out)
    text = out.read_text(encoding="utf-8")
    assert info["core_ok"] is False and info["all_psd"] is False
    assert info["witnesses"] == ["n3_J2", "n4_J5"]
    assert "coreOk coreEvidence = false" in text
    assert "theorem h2_klt_psd" not in text
    assert re.search(r"h1_comm_window :\n.*false", text)
    assert "convergent comm commControl (1 / 4) = false" in text
    assert info["five_ok"]["collinear"] is False and info["five_ok"]["ward_diffeo"] is True
    assert re.search(r"h2_five_collinear :\n.*= \[true, true, true, false,", text)


@needs_lean
def test_tampered_packet_outcomes_compile(tmp_path):
    src = tmp_path / "tampered.json"
    src.write_text(json.dumps(tampered_packet()), encoding="utf-8")
    out = tmp_path / "Data.lean"
    lean_gen.generate(src, out)
    unit = (LANE / "lean" / "Wave51R3.lean").read_text(encoding="utf-8") + out.read_text(encoding="utf-8")
    code, output = lean_check.run_lean(LEAN, unit)
    assert code == 0 and output.strip() == "", output


@needs_lean
def test_lean_certificates_compile_and_audit_axioms():
    # The full statement-mutation run lives in reproduce.py --check, which compares it with results/lean.json.
    live = lean_check.check(write=False, mutate=False)
    assert live["lean_version"].startswith("Lean (version 4.36.0,")
    assert live["theorems"] >= 80
    assert set(live["axioms_union"]) <= {"propext", "Classical.choice", "Quot.sound"}
    assert all(live["theorem_counts"][p] > 0 for p in ("H1", "H2", "H3"))
    path = LANE / "results" / "lean.json"
    if not path.is_file():
        pytest.skip("results/lean.json not written yet")
    report = json.loads(path.read_text(encoding="utf-8"))
    for key in ("lean_version", "theorems", "axioms", "axioms_union", "theorem_counts", "files", "data_source"):
        assert report[key] == live[key], key
    assert [[m["theorem"], m["old"], m["new"]] for m in report["mutant_list"]] == live["mutant_targets"]
    assert report["mutants"] >= 40 and report["rejected"] == report["mutants"] and not report["survivors"]
    assert all(m["rejected"] and m["error"] for m in report["mutant_list"])
    covered = {m["theorem"] for m in report["mutant_list"]}
    names = {n.split(".", 1)[1].removeprefix("Data.") for n in report["axioms"]}
    assert names <= covered


def test_report_has_no_timings():
    path = LANE / "results" / "lean.json"
    if not path.is_file():
        pytest.skip("results/lean.json not written yet")
    report = json.loads(path.read_text(encoding="utf-8"))

    def keys(obj):
        if isinstance(obj, dict):
            for k, v in obj.items():
                yield k
                yield from keys(v)
        elif isinstance(obj, list):
            for v in obj:
                yield from keys(v)

    assert not [k for k in keys(report) if re.search(r"time|second|wall|duration|elapsed", k, re.I)]
    assert report["rejected"] == report["mutants"] >= 40


def test_deliverable_hygiene():
    # Built from fragments so this file does not contain the strings it scans for.
    banned = [bytes([111, 114, 120]).decode(), "w" + "26-1", "ab0a" + "e252"]
    banned += ["/" + root + "/" for root in ("users", "home", "private", "tmp")]
    for rel in DELIVERABLES:
        path = LANE / rel
        if not path.is_file():
            continue
        low = path.read_text(encoding="utf-8").lower()
        hits = [b for b in banned if b in low]
        assert not hits, (rel, hits)
