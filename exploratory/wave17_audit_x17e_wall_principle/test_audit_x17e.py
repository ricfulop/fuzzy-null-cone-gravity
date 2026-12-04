"""Tests for Audit X17E. Run from this folder:

OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 \
PYTHONDONTWRITEBYTECODE=1 python3 -m pytest -p no:cacheprovider -W error -v test_audit_x17e.py
"""

from collections import Counter
from copy import deepcopy
from fractions import Fraction
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess

import mpmath as mp
import numpy as np
import pytest

import finite_bath_audit
import handoff_audit
import lean_audit
import reproduce
from angular import certified_re_d_sign, corotation_phase
from teukolsky import Hole, barrier_B

HERE = Path(__file__).resolve().parent
TOKEN = bytes([111, 114, 120])
# byte-identical copies of git blobs: 7ae8031 (16E bank), 582dc8e (17E outputs), 439c56b (X16E audit)
INPUT_SHA = {
    "echo_template_7ae8031.json": "d0c157a7792198c396bb3cea40b6a88bf7b0060c05975bb5816a9f54a2c3bf4f",
    "t17e_finite_bath_results.json": "b74367f9e0fc302964d20d15ecf0fdd480cb9b769c94d1420fdca15eedf89a42",
    "t17e_lean_results.json": "dc0cec75de87cd9525b3c170b52a819d86122f564a48e3b0766d23260f69f8a1",
    "t17e_principle_results.json": "4a59dcca8132ecaae3c3b0a052ff7baca7033a1a99e8de7070456e3b6bec3a29",
    "t17e_wall_principle_handoff.json": "2443ada822132b108a3803e7ab4d14d82b50769725b62737cc7f9589a958cc44",
    "t17e_winding_results.json": "4634de25b730c4de7346c045b975f70b482b15858435a5ca6724a7f1328cef71",
    "x16e_audit_results_439c56b.json": "bdec0e7bfc7817e8279811f5c81b36ddd1342d4b3f5b2f055dff91987c272b91",
}


@pytest.fixture(scope="session", autouse=True)
def clean_bytecode():
    yield
    for path in HERE.rglob("*.pyc"):
        path.unlink()
    for path in HERE.rglob("__pycache__"):
        shutil.rmtree(path)


def strict(path):
    def unique(pairs):
        keys = [k for k, _ in pairs]
        assert len(keys) == len(set(keys)), path
        return dict(pairs)

    def reject(token):
        raise ValueError(token)

    return json.loads(Path(path).read_text(), parse_constant=reject, object_pairs_hook=unique)


def canonical(payload):
    return json.dumps(payload, allow_nan=False, sort_keys=True)


def verify_audit(document):
    assert canonical(document) == canonical(reproduce.aggregate())


def verify_wave18(document):
    assert canonical(document) == canonical(reproduce.wave18_handoff(reproduce.aggregate()))


# ----------------------------------------------------------------- headline lock
def test_headline_json_regenerates_exactly():
    verify_audit(strict(HERE / "audit_results.json"))
    verify_wave18(strict(HERE / "wave18_handoff.json"))


@pytest.mark.parametrize("keys,new_value", [
    (("verdict",), "PASS"),
    (("no_derived_kerr_echo_status",), "CERTIFIED"),
    (("severity_tally", "MAJOR"), 1),
    (("critical_spin_22", "certified_bracket", 0), "0.70"),
    (("local_small_gap_count_adopted_port", "GW190519_153544"), 0),
    (("posterior_surrogate_prob_count_differs", "GW190519_153544"), 0.05),
    (("windings_disagree",), 1),
    (("first_revival_s", "GW150914"), 34.87427517449214),
    (("t17e_json_mutations_caught",), 5),
    (("lean", "theorems"), 12),
    (("sub_verdicts", "threshold_count"), "CONFIRMED"),
])
def test_headline_mutation_detected(keys, new_value):
    document = deepcopy(reproduce.aggregate())
    node = document
    for key in keys[:-1]:
        node = node[key]
    node[keys[-1]] = new_value
    with pytest.raises(AssertionError):
        verify_audit(document)


@pytest.mark.parametrize("keys,new_value", [
    (("status",), "PASS"), (("derived_echo",), True), (("new_rows",), ["fabricated"]),
    (("bank_use_counts", "null_control"), 9),
])
def test_wave18_mutation_detected(keys, new_value):
    document = deepcopy(reproduce.wave18_handoff(reproduce.aggregate()))
    node = document
    for key in keys[:-1]:
        node = node[key]
    node[keys[-1]] = new_value
    with pytest.raises(AssertionError):
        verify_wave18(document)


def test_headline_values():
    audit = strict(HERE / "audit_results.json")
    assert audit["severity_tally"] == {"CRITICAL": 0, "MAJOR": 2, "MINOR": 5, "VERIFIED_PASS": 6, "OPEN": 2}
    assert audit["windings_replicated"] == 112 and audit["windings_disagree"] == 0
    assert audit["local_small_gap_count_adopted_port"] == {"GW150914": 0, "GW190519_153544": 1}
    assert audit["local_small_gap_count_flipped_port"] == {"GW150914": 1, "GW190519_153544": 0}
    assert 0.748 < audit["critical_spin_22"]["numerical"] < 0.7495
    assert audit["critical_spin_inside_90pct"] == {"GW150914": False, "GW190519_153544": True}
    assert audit["radial_vs_frobenius_phase_max_abs_diff"] < 1e-11
    assert audit["finite_bath_all_within_t17e_bounds"] and audit["handoff_integrity_pass"]
    assert audit["t17e_pytest_counts"] == {"passed": 23}
    assert audit["t17e_ancestry_ok"] and audit["t17e_mirror_identical"]
    assert audit["t17e_uncaught_mutations"] == ["principle_entropy_loop_gain", "winding_h0p05_count_both_methods"]
    assert audit["symbolic_residuals_zero"]


# ----------------------------------------------------------------- live recomputation
def test_frobenius_resonance_symbolic():
    import frobenius
    assert set(frobenius.check_resonance().values()) == {"0"}
    gap = frobenius.check_small_gap_algebra()
    assert gap["abs_R_minus_1"] == "0" and gap["u0_minus_formula"] == ["0"]


def test_certified_critical_spin_bracket():
    lo, _, _ = certified_re_d_sign(Fraction("0.748"))
    hi, _, _ = certified_re_d_sign(Fraction("0.7495"))
    assert lo.a > 0 and hi.b < 0


def test_corotation_phase_matches_radial_solver():
    mp.mp.dps = 30
    for spin, expected in ((0.69, -0.19852064007031772), (0.79, 0.16116102341891858)):
        phi = float(corotation_phase(mp.mpf(spin))["phi"])
        assert phi == pytest.approx(expected, abs=1e-11)
        B = barrier_B(Hole(spin), 2.5e-4)
        assert math.atan2(B.imag, B.real) == pytest.approx(phi, abs=2e-3)


def test_handoff_integrity_live_and_mutation():
    result = handoff_audit.audit()
    assert result == strict(HERE / "handoff_audit_results.json") and result["pass"]
    handoff = strict(HERE / "input" / "t17e_wall_principle_handoff.json")
    altered = deepcopy(handoff)
    altered["rows"][40]["use"] = "null_control"
    assert not handoff_audit.audit(handoff=altered)["pass"]
    altered = deepcopy(handoff)
    altered["rows"][3]["epsilon"] = 1e-11
    assert not handoff_audit.audit(handoff=altered)["pass"]


def test_finite_bath_direct_sum_spot():
    z = complex(0.5, finite_bath_audit.ETA)
    for width, bound in ((None, 0.0026), (0.1, 0.0026), (1.0, 0.00026)):
        Z = finite_bath_audit.direct_impedance(z, width)
        target = finite_bath_audit.target(0.5, width)
        assert abs(Z - target) / abs(target) < bound and Z.real > 0
    assert 4 * math.pi / finite_bath_audit.STEP == pytest.approx(102943.70807283)


def test_lean_and_live_mutations():
    recorded = strict(HERE / "lean_audit_results.json")
    assert recorded == lean_audit.check()
    assert recorded["theorems"] == 13 and len(recorded["mutations"]) == 6
    assert set(recorded["axioms"]) <= {"propext", "Classical.choice", "Quot.sound"}


def test_component_results_consistent():
    wind = strict(HERE / "winding_audit_results.json")
    rows = [r for e in wind["events"].values() for r in e["rows"]]
    assert len(rows) == 112 and all(r["agrees_with_t17e"] for r in rows)
    assert all(r["contour_unresolved_steps"] == 0 for r in rows)
    assert all(r["ray_crossing_count"] == r["contour_winding_integer"] for r in rows)
    spin = strict(HERE / "spin_scan_results.json")
    assert spin["certified_re_D"]["0.748"]["sign"] == 1 and spin["certified_re_D"]["0.7495"]["sign"] == -1
    assert spin["certified_re_D"]["0.69"]["sign"] == 1 and spin["certified_re_D"]["0.79"]["sign"] == -1
    area = strict(HERE / "area_check_results.json")
    assert area["GW190519_153544"]["exceeds_unity"] and not area["GW150914"]["exceeds_unity"]
    assert all(v["abs_diff_vs_t17e"] < 1e-6 for v in area.values())


# ----------------------------------------------------------------- hygiene
def test_input_provenance():
    for name, expected in INPUT_SHA.items():
        assert hashlib.sha256((HERE / "input" / name).read_bytes()).hexdigest() == expected


def test_hygiene():
    settings = {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
                "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}
    assert {k: os.getenv(k) for k in settings} == settings
    for path in HERE.rglob("*.json"):
        strict(path)
    for path in HERE.rglob("*"):
        if path.is_file() and path.suffix != ".pyc" and "__pycache__" not in path.parts:
            assert TOKEN not in str(path.relative_to(HERE)).lower().encode()
            assert TOKEN not in path.read_bytes().lower(), path
            if path.suffix in {".md", ".py", ".json", ".tsv", ".lean"}:
                assert not [b for b in path.read_bytes() if b < 32 and b not in (9, 10)], path
    rows = (HERE / "decisions.tsv").read_text().strip().splitlines()[1:]
    assert len(rows) == len(set(rows)) == len({r.split("\t")[0] for r in rows})
    assert all(len(r.split("\t")) == 3 for r in rows)
    report = (HERE / "report.md").read_text()
    assert report.rsplit("\n## ", 1)[1].startswith("Honest Open Limits\n")
    tally = Counter(re.findall(r"^\| (CRITICAL|MAJOR|MINOR|VERIFIED_PASS|OPEN) \|", report, re.MULTILINE))
    expected = {k: v for k, v in strict(HERE / "audit_results.json")["severity_tally"].items() if v}
    assert dict(tally) == expected
    assert "**certified**" in report.lower() and "numerical" in report.lower()
    assert "\\operatorname" in report and "\\Sigma_P" in report


def test_figure_fonts_and_png():
    fonts = subprocess.run(["/opt/homebrew/bin/pdffonts", str(HERE / "spin_phase.pdf")],
                           capture_output=True, text=True, check=True).stdout
    names = {line.split()[0].split("+")[-1] for line in fonts.splitlines()[2:] if line.strip()}
    assert names and names <= {"ArialMT", "Arial-BoldMT"}
    from PIL import Image
    with Image.open(HERE / "spin_phase.png") as image:
        dpi = image.info.get("dpi", (0, 0))
        assert round(dpi[0]) == 300 and image.size[0] >= 2000
    assert "$" not in (HERE / "make_figure.py").read_text()
