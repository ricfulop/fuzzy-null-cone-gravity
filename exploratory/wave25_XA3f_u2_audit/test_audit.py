"""Tests for the cross-family X-A3f-U2 audit of quasar c47d25b6 (U2).

Run (from this folder; in a .git-less mirror set GIT_DIR to the repository's .git):
  PYTHONDONTWRITEBYTECODE=1 uv run --isolated --no-project --with python-flint==0.9.0 --with mpmath --with sympy \
      --with pytest python -m pytest -p no:cacheprovider -W error -q test_audit.py
"""
import copy
import hashlib
import json
import os
import shutil
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
os.chdir(HERE)
sys.path.insert(0, str(HERE))

import flint  # noqa: E402
import mpmath as mp  # noqa: E402
import pytest  # noqa: E402

import make_verdict as MV  # noqa: E402
import q2_smeared_bounds as Q2  # noqa: E402
import q3_interval_replay as Q3  # noqa: E402
import q5_hygiene as Q5  # noqa: E402

BANNED = chr(111) + chr(114) + chr(120)
Q = flint.fmpq


@pytest.fixture(scope="session", autouse=True)
def _pyc_teardown():
    yield
    for d in HERE.rglob("__pycache__"):
        shutil.rmtree(d, ignore_errors=True)


def _load(name):
    raw = (HERE / name).read_bytes()
    assert Q5.strict(raw, str(name))
    return json.loads(raw)


# ---------------------------------------------------------------- stored results and verdict
@pytest.mark.parametrize("probe,name", list(MV.RESULTS.items()))
def test_each_probe_passes_exactly_true(probe, name):
    assert _load(name)[f"{probe}_pass"] is True


def test_verdict_file_equals_rebuild():
    stored = (HERE / "audit_verdict.json").read_text()
    assert stored == json.dumps(MV.build(), indent=1, sort_keys=True) + "\n"
    v = _load("audit_verdict.json")
    assert v["verdict"] == "AUDIT_CONFIRMED_WITH_NOTES"
    assert (v["critical"], v["major"], v["minor"], v["info"]) == (0, 0, 3, 6)
    assert v["link1_pass_claimed"] is False and v["tracked_runs"] == 0 and v["remote_spend_usd"] == 0
    assert v["u2_grade_confirmed"] == "CERTIFIED_FINITE_WINDOW"
    assert v["certified_channels"]["distinct_J"] == 57


def test_q1_results_unchanged_since_basalt_3054():
    assert hashlib.sha256((HERE / "q1_results.json").read_bytes()).hexdigest().startswith("cdb9c4c8")


def test_target_pins_all_match():
    for rel, h in Q2.GATE["target"]["files_sha256"].items():
        assert hashlib.sha256(Q2.git_show(rel)).hexdigest() == h, rel


# ---------------------------------------------------------------- verdict-rule mutations
@pytest.mark.parametrize("counts,expected", [((1, 0, 0, 0), "AUDIT_REFUTED"), ((0, 1, 3, 6), "AUDIT_FINDINGS_MAJOR"),
                                             ((0, 0, 3, 0), "AUDIT_CONFIRMED_WITH_NOTES"), ((0, 0, 0, 0), "AUDIT_CONFIRMED")])
def test_verdict_rule(counts, expected):
    assert MV.rule(*counts) == expected


def test_failed_probe_blocks_confirmation(tmp_path, monkeypatch):
    for f in list(MV.RESULTS.values()) + ["design_gate.json"]:
        shutil.copy(HERE / f, tmp_path / f)
    r = json.loads((tmp_path / "q3_results.json").read_text())
    r["Q3_pass"] = False
    (tmp_path / "q3_results.json").write_text(json.dumps(r))
    monkeypatch.setattr(MV, "HERE", tmp_path)
    assert MV.build()["verdict"] == "AUDIT_FINDINGS_MAJOR"


def test_truthy_pass_flag_rejected(tmp_path, monkeypatch):
    for f in list(MV.RESULTS.values()) + ["design_gate.json"]:
        shutil.copy(HERE / f, tmp_path / f)
    r = json.loads((tmp_path / "q2_results.json").read_text())
    r["Q2_pass"] = "true"
    (tmp_path / "q2_results.json").write_text(json.dumps(r))
    monkeypatch.setattr(MV, "HERE", tmp_path)
    assert MV.build()["probe_pass"]["Q2"] is False


# ---------------------------------------------------------------- independent spot recomputation
def test_q2_moments_and_c1_free_coefficients():
    M1, M3, M5 = Q2.I(0), Q2.I(1), Q2.I(2)
    assert (str(M1), str(M3), str(M5)) == ("1/120", "1/4480", "1/80640")
    det = M1 * M5 - M3 * M3
    assert (str(M1 * M5 / det), str(-M1 * M3 / det)) == ("56/29", "-1008/29")
    assert all(Q3.MOM[n] == Q(Q2.I(n).numerator, Q2.I(n).denominator) for n in range(40))


def test_q2_exact_L_eps_against_quadrature():
    mp.mp.dps = 40
    e = mp.mpf("1e-3")
    exact = mp.log(1 / (2 * e)) - mp.mpf(25) / 12 + 8 * e - 12 * e**2 + mp.mpf(32) / 3 * e**3 - 4 * e**4
    assert abs(mp.quad(lambda p: (1 - 2 * p) ** 4 / p, [e, mp.mpf("0.01"), mp.mpf("0.5")]) - exact) < 1e-30
    assert (mp.log(1 / (2 * e)) - mp.mpf(25) / 12) < exact  # m1: the printed form is the tighter (unproved) one


def test_q3_last_channel_certified_exactly():
    alpha, a0, a1 = Q3.CONFIGS["ortho_c1_free_alpha_3_10"]
    c = Q3.kernel_poly(55, 5, alpha, a0, a1)
    r = Q3.certify_exact(c, Q3.tail_ub(alpha, a0, a1, 5))
    assert r["certified"] is True
    assert flint.fmpq_poly(c)(Q(1)) - Q3.tail_ub(alpha, a0, a1, 5) > Q(4238, 10**9)


# ---------------------------------------------------------------- mutation tests (must break)
def test_mutation_alpha_4_10_refuted():
    alpha, a0, a1 = Q(4, 10), *Q3.CONFIGS["ortho_c1_free_alpha_3_10"][1:]
    c = Q3.kernel_poly(6, 5, alpha, a0, a1)
    assert Q3.certify_exact(c, Q3.tail_ub(alpha, a0, a1, 5))["certified"] is False
    assert flint.fmpq_poly(c)(Q(24, 25)) - Q3.tail_ub(alpha, a0, a1, 5) < 0


def test_mutation_inflated_tail_breaks_last_channel():
    alpha, a0, a1 = Q3.CONFIGS["ortho_c1_free_alpha_3_10"]
    c = Q3.kernel_poly(55, 5, alpha, a0, a1)
    t = Q3.tail_ub(alpha, a0, a1, 5)
    assert Q3.certify_exact(c, t + Q(43, 10**7))["certified"] is False   # above the true minimum 4.2383e-6
    assert Q3.certify_exact(c, t + Q(40, 10**7))["certified"] is True    # just below it


def test_mutation_wrong_geometric_weight_changes_kernel():
    alpha, a0, a1 = Q3.CONFIGS["pure_positive_alpha_7_10"]
    assert Q3.kernel_poly(7, 3, alpha, a0, a1, N=16) != Q3.kernel_poly(7, 3, alpha, a0, a1, N=15)


def test_mutation_wrong_ortho_coeff_leaks_c1():
    M1, M3 = Q2.I(0), Q2.I(1)
    assert Q2.Fr(57, 29) * M3 + Q2.Fr(-1008, 29) * Q2.I(2) != 0 and Q2.Fr(56, 29) * M3 + Q2.Fr(-1008, 29) * Q2.I(2) == 0
    assert M1 != 0


# ---------------------------------------------------------------- tamper tests
def test_tamper_verdict_counts_detected():
    v = copy.deepcopy(_load("audit_verdict.json"))
    v["minor"] = 0
    assert v != MV.build()


def test_tamper_results_sha_detected():
    v = _load("audit_verdict.json")
    for f, h in v["results_sha256"].items():
        assert hashlib.sha256((HERE / f).read_bytes()).hexdigest() == h
    assert any(h != "0" * 64 for h in v["results_sha256"].values())


def test_tamper_target_pin_detected(monkeypatch):
    gate = copy.deepcopy(Q2.GATE)
    k = next(iter(gate["target"]["files_sha256"]))
    gate["target"]["files_sha256"][k] = "0" * 64
    monkeypatch.setattr(Q2, "GATE", gate)
    with pytest.raises(AssertionError, match="target pin mismatch"):
        Q2.git_show(k)


@pytest.mark.parametrize("bad", [b'{"a": NaN}', b'{"a": 1, "a": 2}', b'{"a": "x\x01"}'])
def test_strict_loader_rejects(bad):
    with pytest.raises((ValueError, AssertionError)):
        Q5.strict(bad, "fixture")


# ---------------------------------------------------------------- hygiene
def test_strict_json_everywhere():
    for p in sorted(HERE.glob("*.json")):
        _load(p.name)


def test_banned_token_absent():
    for p in sorted(HERE.rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts:
            assert BANNED not in p.read_bytes().decode("utf-8", "replace").lower(), p.name
            assert BANNED not in p.name.lower()


def test_no_secret_values_or_env_dumps_in_audit():
    for p in sorted(HERE.glob("*")):
        if not p.is_file():
            continue
        txt = p.read_text(errors="replace")
        lo = txt.find("SECRET_PAT = re.compile(") if p.name == "q5_hygiene.py" else -1
        hi = txt.find("NEEDLE_PAT = ", lo) if lo >= 0 else -1
        for m in Q5.SECRET_PAT.finditer(txt):  # only the scanner's own pattern literal may match
            assert lo >= 0 and lo <= m.start() < hi, (p.name, m.group(0))
    planted = "OPENAI_API" + "_KEY=" + '"sk-' + "0123456789abcdefXYZ" + '"'  # built at runtime, not a literal
    assert Q5.SECRET_PAT.search(planted)  # live scanner control


def test_no_target_imports():
    for p in HERE.glob("*.py"):
        src = p.read_text()
        for mod in ("a3f_dispersive_bounds", "verdict", "a3f_tree_eft", "a3f_sm_discontinuities", "reproduce"):
            assert f"import {mod}\n" not in src and f"from {mod} import" not in src, (p.name, mod)


def test_decisions_tsv_no_duplicates():
    rows = [r for r in (HERE / "decisions.tsv").read_text().splitlines() if r.strip()]
    ids = [r.split("\t")[0] for r in rows[1:]]
    assert len(rows) == len(set(rows)) and len(ids) == len(set(ids))
