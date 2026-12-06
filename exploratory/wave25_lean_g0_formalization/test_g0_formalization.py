"""Hygiene, reproduction, Lean cross-check and mutation tests for the Lean-G0 lane.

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
import g0_independent as g0  # noqa: E402

LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
LEAN_FILE = HERE / "G0Cert.lean"
BANNED = "".join(chr(c) for c in (111, 114, 120))  # the banned token from the addendum, built without literal
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
GATE_SHA256 = "4027f64a872d2c36489161f0e8e368757a3593f12f9c633cde9df6779549d586"
EXPECTED_THEOREMS = 14


def _sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _strict_load(path):
    def _reject(token):
        raise ValueError(f"non-RFC-8259 constant {token} in {path.name}")

    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def _lean_env():
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return env


def _run_lean(path):
    return subprocess.run([LEAN, str(path)], capture_output=True, text=True,
                          env=_lean_env(), check=False)


def _parse_q(text):
    num, den = text.strip().split("/")
    return F(int(num), int(den))


def _parse_aff(text):
    inner = text.strip()[1:-1]
    a, b = inner.split(", ")
    return (_parse_q(a), _parse_q(b))


def _headline_from_python():
    res, _ = g0.evaluate()
    m = res["mellin_constants"]
    return {
        "G0a": res["G0a"],
        "G0b": res["G0b"],
        "G0c_log": res["G0c_log"],
        "G0c_const": res["G0c_const"],
        "G0d_b3": res["G0d_b3"],
        "G0d_b5": res["G0d_b5"],
        "G0d_b7": res["G0d_b7"],
        "M0": m["M0"],
        "M2": m["M2"],
        "M4": m["M4"],
        "M6": m["M6"],
    }


def _mismatches(handoff_headline, expected):
    return sorted(k for k in expected if handoff_headline.get(k) != expected[k])


@pytest.fixture(scope="session", autouse=True)
def _teardown_bytecode():
    yield
    for p in HERE.rglob("__pycache__"):
        shutil.rmtree(p, ignore_errors=True)
    for p in HERE.rglob("*.pyc"):
        p.unlink(missing_ok=True)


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
        _strict_load(p)


def test_frozen_gate_unchanged_since_freeze_commit():
    assert _sha256(HERE / "design_gate.json") == GATE_SHA256


def test_no_figures_produced():
    assert not [p for p in HERE.rglob("*") if p.suffix.lower() in {".png", ".pdf", ".svg"}]


def test_decisions_rows_are_unique():
    lines = [ln for ln in (HERE / "decisions.tsv").read_text(encoding="utf-8").splitlines() if ln.strip()]
    body = lines[1:]
    assert len(body) == len(set(body))


def test_report_has_required_sections():
    text = (HERE / "report.md").read_text(encoding="utf-8")
    assert "Honest Open Limits" in text
    for label in ("VERIFIED_PASS", "OPEN"):
        assert label in text


# ---------------------------------------------------------------- Python re-derivation

def test_python_identities_all_pass_and_match_disk():
    res, verdict = g0.evaluate()
    assert all(verdict.values()), verdict
    on_disk = _strict_load(HERE / "g0_identities.json")
    assert on_disk["exact"] == res
    assert on_disk["checks"] == verdict
    assert on_disk["all_in_scope_pass"] is True


def test_mpmath_mellin_constants_agree_with_closed_form():
    doc = _strict_load(HERE / "g0_identities.json")
    rows = doc["mpmath_mellin_cross_check"]
    assert set(rows) == {f"M{n}" for n in range(7)}
    for name, row in rows.items():
        assert float(row["abs_difference"]) < 1e-30, name


def test_python_mutation_M4_is_detected():
    mutated = dict(g0.BRACKET_DEFAULT)
    mutated[2] = (F(2100, 8), F(-52, 8))  # the a2 c1-coefficient moved from -51/8 to -52/8
    _, verdict = g0.evaluate(mutated)
    assert not all(verdict.values())
    assert any(v is False for v in verdict.values())


def test_numeric_observation_is_labelled_and_not_gated():
    doc = _strict_load(HERE / "g0d_numeric_check.json")
    assert doc["label"].startswith("NUMERICAL")
    assert len(doc["rows"]) == 10


# ---------------------------------------------------------------- Lean

def test_lean_compiles_with_no_errors_or_warnings():
    proc = _run_lean(LEAN_FILE)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert proc.stderr == "", proc.stderr


def test_lean_source_has_no_placeholder_or_declared_axioms():
    text = LEAN_FILE.read_text(encoding="utf-8")
    for token in ("sorry", "native_decide", "admit", "axiom"):
        assert re.search(rf"\b{token}\b", text) is None, token


def test_lean_axioms_within_allowed_set_for_all_theorems():
    proc = _run_lean(LEAN_FILE)
    lines = [ln for ln in proc.stdout.splitlines() if "depends on axioms" in ln]
    assert len(lines) == EXPECTED_THEOREMS
    for line in lines:
        inside = line.split("[", 1)[1].rsplit("]", 1)[0]
        names = {x.strip() for x in inside.split(",") if x.strip()}
        assert names <= ALLOWED_AXIOMS, line


def test_lean_values_match_python_exactly():
    proc = _run_lean(LEAN_FILE)
    assert proc.returncode == 0
    phi_lean, mellin_lean, mcoeff_lean, scalars = {}, {}, {}, {}
    for line in proc.stdout.splitlines():
        m = re.match(r"^PHI (\d+) (\(.*\))$", line)
        if m:
            phi_lean[int(m.group(1))] = _parse_aff(m.group(2))
            continue
        m = re.match(r"^MELLIN (\d+) (\S+)$", line)
        if m:
            mellin_lean[int(m.group(1))] = _parse_q(m.group(2))
            continue
        m = re.match(r"^MELLINCOEFF (\d+) (\(.*\))$", line)
        if m:
            mcoeff_lean[int(m.group(1))] = _parse_aff(m.group(2))
            continue
        m = re.match(r"^(INT01_0|INT01_2|LOGCOEFF|CONSTPART) (\(.*\))$", line)
        if m:
            scalars[m.group(1)] = _parse_aff(m.group(2))
    phi_py = g0.expand_phi()
    for n in range(8):
        assert phi_lean[n] == phi_py.get(n, g0.ZERO), f"phi_{n}"
    mel_py = g0.mellin_series(phi_py, 6)
    for n in range(7):
        assert mellin_lean[n] == g0.mellin_constant(n), f"M_{n}"
        assert mcoeff_lean[n] == mel_py[n], f"mellin coefficient {n}"
    assert scalars["INT01_0"] == g0.integral_0_1(phi_py, 0)
    assert scalars["INT01_2"] == g0.integral_0_1(phi_py, 2)
    _, logc, const = g0.inverse_square_pieces(phi_py)
    assert scalars["LOGCOEFF"] == logc
    assert scalars["CONSTPART"] == const


MUTANTS = {
    "M1_G0c_const_42_to_43": ("⟨⟨42, 1⟩, ⟨-91, 30⟩⟩", "⟨⟨43, 1⟩, ⟨-91, 30⟩⟩"),
    "M2_G0d_b3_75_8_to_76_8": ("⟨⟨-525, 2⟩, ⟨75, 8⟩⟩", "⟨⟨-525, 2⟩, ⟨76, 8⟩⟩"),
    "M3_Bp_constant_3780_to_3781": ("⟨⟨-3780, 8⟩, ⟨63, 8⟩⟩", "⟨⟨-3781, 8⟩, ⟨63, 8⟩⟩"),
}


def test_lean_mutants_break_compilation(tmp_path):
    src = LEAN_FILE.read_text(encoding="utf-8")
    results = {}
    for name, (old, new) in MUTANTS.items():
        assert src.count(old) == 1, name
        mutated = tmp_path / f"{name}.lean"
        mutated.write_text(src.replace(old, new, 1), encoding="utf-8")
        proc = _run_lean(mutated)
        combined = proc.stdout + proc.stderr
        results[name] = {"exit_code": proc.returncode, "error_reported": "error" in combined}
        assert proc.returncode != 0 and "error" in combined, name
    (HERE / "mutation_results_lean.json").write_text(
        json.dumps(results, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")


# ---------------------------------------------------------------- handoff

def test_handoff_headline_matches_python_and_tamper_is_detected():
    handoff = _strict_load(HERE / "handoff.json")
    expected = _headline_from_python()
    assert _mismatches(handoff["headline"], expected) == []
    tampered = json.loads(json.dumps(handoff["headline"]))
    tampered["G0c_const"] = {"const": "43", "c1": "-91/30"}
    assert _mismatches(tampered, expected) == ["G0c_const"]
    tampered_mellin = json.loads(json.dumps(handoff["headline"]))
    tampered_mellin["M2"] = "1"
    assert _mismatches(tampered_mellin, expected) == ["M2"]


def test_handoff_inputs_hash_to_current_files():
    handoff = _strict_load(HERE / "handoff.json")
    for name, digest in handoff["input_sha256"].items():
        assert _sha256(HERE / name) == digest, name
