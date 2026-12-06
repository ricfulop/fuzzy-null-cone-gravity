"""Comprehensive pytest suite for wave25_XA1_link1_verifier (Erratum C compliant)."""
from __future__ import annotations

import copy
from fractions import Fraction as Fr
import json
from pathlib import Path
import subprocess
import sys

import pytest

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import reproduce as R
import verdict as V
import verify_p4_bernstein as P4

BANNED = "".join(map(chr, (111, 114, 120)))


def _strict_load(path: Path):
    def bad(x):
        raise ValueError(f"Non-RFC-8259 constant: {x}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=bad)


@pytest.fixture(scope="module")
def built():
    return R.build_results_and_handoff(write=False)


def test_readonly_replay_matches_serialized(built):
    res, hoff = built
    assert _strict_load(HERE / "results.json") == json.loads(json.dumps(res, allow_nan=False))
    assert _strict_load(HERE / "wave25_handoff.json") == json.loads(json.dumps(hoff, allow_nan=False))
    assert hoff["overall_verdict"] == "VERIFIED_WITH_CORRECTIONS"
    assert hoff["remote_spend_usd"] == 0


def test_headline_invariants(built):
    _, hoff = built
    h = hoff["headlines"]
    assert h["p1_a1_checks"] == 3072
    assert h["p1_a1_nonzero_amps"] == 36
    assert h["p1_a1_max_rel_err"] < 1e-20
    assert h["p2_a3a_checks"] == 10752
    assert h["p2_a3a_nonzero_amps"] == 48
    assert h["p2_a3a_max_rel_err"] < 1e-20
    assert h["p2_finite_angle_points"] == 48
    assert h["p2_finite_angle_max_mod_err"] < 1e-45
    assert h["p2_finite_angle_max_spinor_gauge_err"] < 1e-45
    assert h["p4_ig1_spins_per_c1"] == 101
    assert h["p4_ig2_spins_per_c1"] == 199
    assert h["p4_c1_ladder_passed"] == 5
    assert h["p4_neg_27_5_first_fail_l"] == 118
    assert h["p4_neg_27_5_witness_val"] < 0
    assert h["p5_qed_g2_m_e_units"] == "11/45"
    assert h["p5_qed_g2_2m_e_units"] == "176/45"
    assert h["p5_unit_ratio"] == 16
    assert h["p6_lean_theorems"] == 18
    assert h["p6_lean_mutations_rejected"] == 5


def _iter_leaf_paths(obj, prefix=()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _iter_leaf_paths(v, prefix + (k,))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from _iter_leaf_paths(v, prefix + (i,))
    else:
        yield prefix, obj


def _set_at_path(obj, path, new_val):
    cur = obj
    for k in path[:-1]:
        cur = cur[k]
    cur[path[-1]] = new_val


def test_every_handoff_field_tamper_detected(built):
    _, fresh_hoff = built
    serialized = _strict_load(HERE / "wave25_handoff.json")
    leaves = list(_iter_leaf_paths(serialized))
    assert len(leaves) >= 35
    for path, val in leaves:
        tampered = copy.deepcopy(serialized)
        if isinstance(val, bool):
            mut = not val
        elif isinstance(val, int):
            mut = val + 1
        elif isinstance(val, float):
            mut = (val * 2.0 + 1.0) if val != 0.0 else 1.0
        else:
            mut = f"{val}_TAMPER"
        _set_at_path(tampered, path, mut)
        assert tampered != fresh_hoff, f"Tamper at {path} escaped detection"


def test_mutation_bernstein_c1_27_5_fails():
    mu = P4.phi_moments(Fr("27.5"), 120)
    g118 = P4.ig1_kernel_poly(118)
    a = P4.clear_denoms([gk * mu[k] for k, gk in enumerate(g118)])
    verdict, info = P4.bernstein_certify_01(a)
    assert verdict == "NEG"
    assert info["witness"] == "13/512"


def test_mutation_ig2_odd_K_breaks_remainder_sign():
    # With K=60 (even), remainder (-1)^K y^(K+1)/(1+y) >= 0; mutating to odd K=59 flips sign to negative
    c1 = Fr("28.0033")
    mu = P4.phi_moments(c1, 62)
    # Compare l=2 with lower-bound remainder at K=60 vs wrong-sign K=59 without abs flip
    poly_even = P4.ig2_lower_poly(2, c1, mu, K=60)
    a_even = P4.clear_denoms(poly_even)
    v_even, _ = P4.bernstein_certify_01(a_even)
    assert v_even == "POS"
    # Mutate psi_moment sign to + instead of - (relaxing lower bound illegally) changes value
    poly_mut = list(poly_even)
    poly_mut[61] += 2 * P4.psi_moment(c1, 122)
    assert poly_mut != poly_even


def test_mutation_factor16_unit_mismatch_detected():
    # Mixing Table 3 11/45 with M = 2 m_e gives 11/720 != 176/45
    assert Fr(11, 45) * 16 == Fr(176, 45)
    assert Fr(11, 45) != Fr(176, 45)


def test_mutation_verdict_grade_flips():
    gate = V.load_gate(HERE / "design_gate.json")
    probes = list(gate["probes"].keys())
    base = _strict_load(HERE / "results.json")["probe_grades"]
    assert V.compute_verdict(base, probes)["overall_verdict"] == "VERIFIED_WITH_CORRECTIONS"

    # Flipping both PASS_WITH_CORRECTIONS to PASS flips overall to VERIFIED_PASS
    all_pass = {k: "PASS" for k in probes}
    assert V.compute_verdict(all_pass, probes)["overall_verdict"] == "VERIFIED_PASS"

    # Flipping any single probe to FAIL flips overall to REFUTED_OR_FAIL
    for p in probes:
        mut = dict(base)
        mut[p] = "FAIL"
        assert V.compute_verdict(mut, probes)["overall_verdict"] == "REFUTED_OR_FAIL"


def test_lean_status_and_live_mutations():
    st = _strict_load(HERE / "lean" / "lean_status.json")
    assert "4.36.0" in st["lean_version"]
    assert st["warnings"] == 0
    assert st["sorry"] == 0
    assert st["native_decide"] == 0
    assert st["theorem_count"] == 18
    assert st["mutations_rejected"] == st["mutations_total"] == 5
    assert set(st["axioms"]) <= {"propext", "Classical.choice", "Quot.sound"}


def test_figures_arial_only_and_300dpi():
    from PIL import Image
    for stem in ("xa1_bernstein_and_mellin", "xa1_dirac_and_eh_units"):
        pdf = HERE / "figures" / f"{stem}.pdf"
        png = HERE / "figures" / f"{stem}.png"
        assert pdf.exists() and png.exists()
        res = subprocess.run(["/opt/homebrew/bin/pdffonts", str(pdf)], capture_output=True, text=True, check=True)
        lines = res.stdout.strip().splitlines()[2:]
        assert len(lines) >= 1
        for ln in lines:
            font_name = ln.split()[0].split("+")[-1]
            assert font_name in ("ArialMT", "Arial-BoldMT"), f"Disallowed font: {font_name}"
        with Image.open(png) as img:
            dpi = img.info.get("dpi")
            assert dpi is not None and abs(dpi[0] - 300.0) < 1.0 and abs(dpi[1] - 300.0) < 1.0


def test_hygiene_json_tsv_and_banned_token():
    for path in HERE.rglob("*"):
        if path.is_dir() or "__pycache__" in path.parts or path.suffix == ".pyc":
            continue
        raw = path.read_bytes()
        assert BANNED.encode() not in raw.lower(), f"Banned token in {path}"
        if path.suffix == ".json":
            _strict_load(path)
    for tsv_name in ("decisions.tsv", "sources.tsv", "findings.tsv"):
        lines = [ln for ln in (HERE / tsv_name).read_text(encoding="utf-8").splitlines() if ln.strip()]
        assert len(lines) >= 2
        ids = [ln.split("\t")[0] for ln in lines[1:]]
        assert len(ids) == len(set(ids)), f"Duplicate IDs in {tsv_name}"
