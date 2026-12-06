"""Tests for the HMRV arXiv:2203.08164v2 Example 1 source audit.

Run from this folder:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 \
  ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 pytest -p no:cacheprovider -W error -v
"""
import hashlib
import json
import os
import pathlib
import re
import shutil
import subprocess
import sys
from fractions import Fraction as F

import pytest

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import source_audit as sa  # noqa: E402

LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
LEAN_FILE = HERE / "SourceAudit.lean"
BANNED = "".join(chr(c) for c in (111, 114, 120))
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
EXTRACTED_TEXT_SHA256 = "bb580c6fc9ace57bc0309433b2fd1786a9c58749e488ca4a4a288cc8767a99ee"
PINS = {
    "design_gate.json": "4b225fb7f60e46ad01ae0a5e90cbc84bd376342fd3426b34c578fc7119538708",
    "design_gate_amendment_1.json": "b804a55a37210625cafd70a279ca8a7dcd6a884afcbdaad3c04177818092393e",
}


@pytest.fixture(scope="session", autouse=True)
def _teardown_bytecode():
    yield
    for p in HERE.rglob("__pycache__"):
        shutil.rmtree(p, ignore_errors=True)
    for p in HERE.rglob("*.pyc"):
        p.unlink(missing_ok=True)


def _sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _strict(path):
    def reject(token):
        raise ValueError(f"non-RFC-8259 constant {token} in {path.name}")

    return json.loads(path.read_text(encoding="utf-8"), parse_constant=reject)


def _results():
    return _strict(HERE / "source_audit_results.json")


def _lean_env():
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return env


def _run_lean(path):
    return subprocess.run([LEAN, str(path)], capture_output=True, text=True,
                          env=_lean_env(), check=False)


def _strip_lean_comments(text):
    text = re.sub(r"/-.*?-/", "", text, flags=re.S)
    return re.sub(r"--[^\n]*", "", text)


def _mismatches(headline, expected):
    return sorted(k for k in expected if headline.get(k) != expected[k])


# ---------------------------------------------------------------- hygiene

def test_banned_token_absent_in_names_and_contents():
    offenders = []
    for p in HERE.rglob("*"):
        if p.is_dir() or "__pycache__" in p.parts:
            continue
        if BANNED in p.name.lower():
            offenders.append(p.name)
        try:
            text = p.read_text(encoding="utf-8")
        except UnicodeDecodeError:
            continue
        if BANNED in text.lower():
            offenders.append(p.name)
    assert offenders == []


def test_json_files_are_rfc8259_strict():
    files = sorted(HERE.glob("*.json"))
    assert files
    for p in files:
        _strict(p)


def test_no_figures_produced():
    assert not [p for p in HERE.rglob("*") if p.suffix.lower() in {".png", ".pdf", ".svg"}]


def test_decisions_rows_are_unique():
    lines = [ln for ln in (HERE / "decisions.tsv").read_text(encoding="utf-8").splitlines() if ln.strip()]
    body = lines[1:]
    assert body and len(body) == len(set(body))


def test_report_has_required_sections():
    text = (HERE / "report.md").read_text(encoding="utf-8")
    assert "Honest Open Limits" in text
    for label in ("VERIFIED_PASS", "NUMERICAL", "OPEN", "MAJOR"):
        assert label in text


# ---------------------------------------------------------------- frozen inputs

def test_frozen_inputs_unchanged_since_their_commits():
    for name, digest in PINS.items():
        assert _sha(HERE / name) == digest, name


def test_gate_pins_the_extracted_source_text():
    gate = _strict(HERE / "design_gate.json")
    assert gate["source"]["extracted_text_sha256"] == EXTRACTED_TEXT_SHA256
    assert gate["source"]["pdf_checked"] is False


# ---------------------------------------------------------------- Lean

def test_lean_compiles_clean_with_standard_axioms():
    proc = _run_lean(LEAN_FILE)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert proc.stderr == ""
    lines = [ln for ln in proc.stdout.splitlines() if "depends on axioms" in ln]
    assert len(lines) == 14
    for line in lines:
        inside = line.split("[", 1)[1].rsplit("]", 1)[0]
        names = {x.strip() for x in inside.split(",") if x.strip()}
        assert names <= ALLOWED_AXIOMS, line


def test_lean_source_has_no_placeholders_or_declared_axioms():
    text = _strip_lean_comments(LEAN_FILE.read_text(encoding="utf-8"))
    for token in ("sorry", "native_decide", "admit", "axiom"):
        assert re.search(rf"\b{token}\b", text) is None, token


def test_lean_mutants_break_compilation(tmp_path):
    src = LEAN_FILE.read_text(encoding="utf-8")
    muts = {
        "M5_n3_constant_1290": ("⟨⟨-1260, 1⟩, ⟨30, 1⟩⟩", "⟨⟨-1290, 1⟩, ⟨30, 1⟩⟩"),
        "M6_cube_p1_minus2": ("⟨-3, 1⟩", "⟨-2, 1⟩"),
        "M7_B_c1_minus_59": ("⟨⟨-3780, 8⟩, ⟨63, 8⟩⟩", "⟨⟨-3717, 8⟩, ⟨63, 8⟩⟩"),
    }
    record = {}
    for name, (old, new) in muts.items():
        assert src.count(old) == 1, name
        f = tmp_path / f"{name}.lean"
        f.write_text(src.replace(old, new, 1), encoding="utf-8")
        proc = _run_lean(f)
        combined = (proc.stdout + proc.stderr).lower()
        record[name] = {"exit_code": proc.returncode, "error_reported": "error" in combined}
        assert proc.returncode != 0 and "error" in combined, name
    assert all(v["error_reported"] for v in record.values())


def test_lean_phi_matches_python_exact_expansion():
    proc = _run_lean(LEAN_FILE)
    assert proc.returncode == 0
    lean_phi = {}
    for line in proc.stdout.splitlines():
        m = re.match(r"^PHI43 (\d+) \((\S+), (\S+)\)$", line)
        if m:
            lean_phi[int(m.group(1))] = (F(m.group(2)), F(m.group(3)))
    assert sorted(lean_phi) == list(range(8))
    py = sa.exact_checks()["phi_coefficients"]
    for n in range(8):
        assert lean_phi[n] == (F(py[str(n)]["const"]), F(py[str(n)]["c1"])), n


# ---------------------------------------------------------------- exact (Python)

def test_exact_checks_reproduce_the_stored_record():
    assert sa.exact_checks() == _results()["exact"]


def test_exact_checks_pass_and_mutants_fail():
    assert sa.exact_checks()["S1_all"] is True
    assert sa.exact_checks(n3_shift=-43)["S1_all"] is False
    cube = sa.exact_checks(cube_coeff_p1=-2)
    assert cube["S1_all"] is False and cube["S2_norm_int_phi"] is False
    assert sa.exact_checks(B_shift=59)["S1_all"] is False


# ---------------------------------------------------------------- kernel identities (NUMERICAL)

def test_kernel_identities_recomputed_and_pass():
    fresh = sa.kernel_checks()
    assert fresh["K_all"] is True
    assert fresh == _results()["kernel_NUMERICAL"]


# ---------------------------------------------------------------- endpoint (NUMERICAL)

def test_endpoint_primary_passes_and_reproduces():
    rec = _results()["endpoint_E1_NUMERICAL"]
    assert rec["primary_all_pass"] is True
    for c1 in ("28.5", "31.0"):
        assert rec["per_c1"][c1]["primary_pass"] is True
    import numpy as np

    bs = np.linspace(250.0, 750.0, 200)
    fit = sa.fit_endpoint(bs, sa.endpoint_residual_data(28.5, bs, 2000))
    stored = rec["per_c1"]["28.5"]["a_cos_b9half"]
    assert abs(fit["a_cos_b9half"] - stored) <= 1e-9 * abs(stored)


def test_endpoint_mutants_fail_the_primary_rule():
    mut = _results()["endpoint_E1_NUMERICAL"]["mutations"]
    for name in ("M8_h1_plus_10", "M9_prefactor_3", "M10_null_zero"):
        assert mut[name]["fails_on_all_c1"] is True, name


def test_endpoint_secondary_failure_is_recorded_not_overridden():
    rec = _results()["endpoint_E1_NUMERICAL"]
    assert rec["pointwise_secondary_all_pass"] is False
    failing = {k for k, v in rec["pointwise_secondary"].items() if not v["pass"]}
    assert failing == {"c1=28.5,b=750.0", "c1=31.0,b=750.0"}
    verdicts = _results()["verdicts"]
    assert verdicts["E1_secondary_pass"] is False
    assert verdicts["E1_primary_pass"] is True


def test_post_hoc_diagnostics_are_labelled_and_consistent():
    data = _results()
    assert "endpoint_diagnostics_POST_HOC_not_in_verdict" in data
    assert "method_validation_POST_HOC_not_in_verdict" in data
    diag = data["endpoint_diagnostics_POST_HOC_not_in_verdict"]
    for c1 in ("28.5", "31.0"):
        v = diag[c1]
        assert abs(v["rel_dev_a9_three_level"]) < 1e-6
        assert abs(v["a11_fit_three_level"]) < 1.0
        assert abs(v["rel_dev_s11"]) < 1e-3
        assert v["pointwise_envelope_scaled"]["750.0"]["env_scaled_residual"] < 0.25
    for name, v in data["method_validation_POST_HOC_not_in_verdict"].items():
        assert abs(v["a9_rel_dev"]) < 1e-3, name
        assert abs(v["s11_rel_dev"]) < 2e-3, name


# ---------------------------------------------------------------- handoff

def test_handoff_matches_results_and_pinned_inputs():
    h = _strict(HERE / "handoff.json")
    v = _results()["verdicts"]
    expected = {
        "S1_S4_exact_pass": v["S1_S4_exact_pass"],
        "K_pass": v["K_pass"],
        "E1_primary_pass": v["E1_primary_pass"],
        "E1_secondary_pass": v["E1_secondary_pass"],
    }
    assert _mismatches(h["headline"], expected) == []
    for name, digest in h["input_sha256"].items():
        assert _sha(HERE / name) == digest, name


def test_handoff_tamper_is_detected():
    h = _strict(HERE / "handoff.json")
    tampered = json.loads(json.dumps(h["headline"]))
    tampered["E1_secondary_pass"] = True
    v = _results()["verdicts"]
    assert _mismatches(tampered, {"E1_secondary_pass": v["E1_secondary_pass"]}) == ["E1_secondary_pass"]
