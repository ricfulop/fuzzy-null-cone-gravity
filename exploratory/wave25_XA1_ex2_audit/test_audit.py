"""Tests for the X-A1-Ex2 audit verdict builder: regeneration, verdict rules, and evidence/loader tamper controls.
Run: PYTHONDONTWRITEBYTECODE=1 uv run -q --isolated --no-project --with pytest python -B -m pytest -p no:cacheprovider -W error -q
"""
import copy
import json
import shutil
from pathlib import Path

import pytest

import audit_verdict as AV

HERE = Path(__file__).resolve().parent
BANNED = "".join(map(chr, (111, 114, 120)))


@pytest.fixture
def rdir(tmp_path):
    for p in [HERE / "design_gate.json", *sorted(HERE.glob("p*_results.json"))]:
        shutil.copy(p, tmp_path / p.name)
    return tmp_path


def edit(d, name, fn):
    path = d / name
    data = json.loads(path.read_text())
    fn(data)
    path.write_text(json.dumps(data))


def test_committed_verdict_regenerates():
    out = AV.build()
    on_disk = json.loads((HERE / "audit_verdict.json").read_text())
    assert on_disk == json.loads(json.dumps(out, sort_keys=True))
    assert out["verdict"] == "AUDIT_FINDINGS_MAJOR" and out["evidence_failed"] == []
    assert out["severity_counts"] == {"CRITICAL": 0, "MAJOR": 3, "MINOR": 4, "INFO": 6}
    assert out["majors_open"] == ["F03"] and len(out["evidence_checks"]) == 20


def test_verdict_rules_cover_all_frozen_classes():
    base = [f for f in AV.LEDGER if f["severity"] in ("MINOR", "INFO")]
    assert AV.verdict_from([])[0] == "AUDIT_CONFIRMED"
    assert AV.verdict_from(base)[0] == "AUDIT_CONFIRMED_WITH_NOTES"
    assert AV.verdict_from(AV.LEDGER)[0] == "AUDIT_FINDINGS_MAJOR"
    crit = copy.deepcopy(AV.LEDGER)
    crit[0]["severity"] = "CRITICAL"
    assert AV.verdict_from(crit)[0] == "AUDIT_REFUTED"


@pytest.mark.parametrize("name,fn", [
    ("p4b_results.json", lambda d: d.__setitem__("P4b_pass", False)),
    ("p1_results.json", lambda d: d.__setitem__("P1_pass", "true")),
    ("p5a_results.json", lambda d: d.__setitem__("P5a_pass", 1)),
    ("p3e2c_results.json", lambda d: d.__setitem__("finding", False)),
    ("p4_results.json", lambda d: d.__setitem__("report_claim_b_hmrv_ge_3p649e25_holds", True)),
    ("p5b_results.json", lambda d: d.__setitem__("undetected", ["5404_double_pi_bhmrv"])),
    ("p5b_results.json", lambda d: d["controls"]["finite_T3_margin_negative"].__setitem__("detected", False)),
    ("p3e2e_results.json", lambda d: d["rows"]["s2_th0_2/3"].__setitem__("M_r_over_u_ub", 17.0)),
    ("p5b_results.json", lambda d: d["controls"]["certified_C_J1_ub_0p1"].__setitem__("detected", True)),
    ("p5b_results.json", lambda d: d["controls"]["3552_1_nsm_zero"].__setitem__("detected", "true")),
    ("p5b_results.json", lambda d: d["controls"].pop("tail_c0_eff_x10_pi")),
    ("p5b_results.json", lambda d: d["controls"].__setitem__("extra", {"detected": True})),
    ("p5b_results.json", lambda d: d["controls"]["certified_C_J1_ub_0p1"].__setitem__("write_rc", 1)),
    ("p5b_results.json", lambda d: d["controls"]["certified_C_J1_ub_0p1"].__setitem__("check_rc", 1)),
    ("p5b_results.json", lambda d: d["controls"]["certified_C_J1_ub_0p1"].__setitem__("verdict", "FAIL")),
    ("p5b_results.json", lambda d: d["controls"]["baseline"].__setitem__("check_rc", 1)),
    ("p5b_results.json", lambda d: d["controls"]["baseline"].__setitem__("write_rc", False)),
    ("p5b_results.json", lambda d: d["controls"]["3552_1_nsm_zero"].__setitem__("verdict", "EX2_UNCONDITIONAL_CERTIFIED_G3_PASS")),
    ("p3e2e_results.json", lambda d: d["rows"]["s1_th0_2/3"].__setitem__("M_r_over_u_ub", -1.0)),
    ("p3e2e_results.json", lambda d: d["rows"]["s1_th0_2/3"].__setitem__("M_r_over_u_ub", 0.01)),
    ("p3e2e_results.json", lambda d: d["rows"]["s1_th0_2/3"].__setitem__("M_r_over_u_ub", False)),
    ("p3e2e_results.json", lambda d: d["rows"]["s2_th0_2/3"].__setitem__("M_r_over_u_ub", True)),
    ("p3e2e_results.json", lambda d: d["rows"]["s2_th0_19/50"].__setitem__("M_r_over_u_ub", 14)),
    ("p3e2e_results.json", lambda d: d["rows"]["s1_th0_19/50"].__setitem__("M_r_over_u_ub", 0.05)),
    ("p3e2e_results.json", lambda d: d["rows"]["s1_th0_19/50"].__setitem__("r_over_u_at_0", "0")),
    ("p3e2e_results.json", lambda d: d["rows"].pop("s2_th0_19/50")),
    ("p3e2e_results.json", lambda d: d["rows"].__setitem__("s1_th0_2/3", None)),
    ("p3e2e_results.json", lambda d: d.__setitem__("rows", [])),
    ("p3e2b_probe_results.json", lambda d: d["summary"].__setitem__("pi:ig1", None)),
    ("p5b_results.json", lambda d: d["controls"].__setitem__("baseline", None)),
    ("p5b_results.json", lambda d: d.__setitem__("controls", None)),
    ("p4_results.json", lambda d: d.__setitem__("E3_vs_replay_rel", None)),
    ("p4_results.json", lambda d: d.pop("E3_upper_bounds_cover_replay")),
    ("p3e2b_probe_results.json", lambda d: d.__setitem__("summary", {})),
    ("p3e2b_probe_results.json", lambda d: d["summary"].pop("pi:ig2")),
    ("p4_results.json", lambda d: d.__setitem__("E3_upper_bounds_cover_replay", {})),
    ("p4_results.json", lambda d: d["E3_vs_replay_rel"].pop("ratio")),
    ("p4_results.json", lambda d: d["E3_vs_replay_rel"].__setitem__("kstar", "0")),
])
def test_evidence_tamper_gives_incomplete(rdir, name, fn):
    edit(rdir, name, fn)
    out = AV.build(rdir)
    assert out["verdict"] == "AUDIT_INCOMPLETE" and out["evidence_failed"]


@pytest.mark.parametrize("name", ["p1_results.json", "p4_results.json", "p5b_results.json"])
def test_non_object_or_missing_results_file_fails_closed(rdir, name):
    (rdir / name).write_text("[]")
    assert AV.build(rdir)["verdict"] == "AUDIT_INCOMPLETE"
    (rdir / name).unlink()
    assert AV.build(rdir)["verdict"] == "AUDIT_INCOMPLETE"


def test_duplicate_key_and_nonfinite_rejected(rdir):
    (rdir / "p4b_results.json").write_text('{"P4b_pass": true, "P4b_pass": true}')
    with pytest.raises(ValueError, match="duplicate"):
        AV.build(rdir)
    (rdir / "p4b_results.json").write_text('{"P4b_pass": true, "x": NaN}')
    with pytest.raises(ValueError, match="non-finite"):
        AV.build(rdir)
    (rdir / "p4b_results.json").write_text('{"P4b_pass": true, "numeric": 1e400}')
    with pytest.raises(ValueError, match="overflowing"):
        AV.build(rdir)
    (rdir / "p4b_results.json").write_text('{"P4b_pass": true, "numeric": -1e400}')
    with pytest.raises(ValueError, match="overflowing"):
        AV.build(rdir)
    for tok in ("-1e-400", "1e-400"):
        (rdir / "p4b_results.json").write_text('{"P4b_pass": true, "numeric": %s}' % tok)
        with pytest.raises(ValueError, match="underflows"):
            AV.build(rdir)
    for tok in ("0.0", "-0.0", "0e-999"):
        (rdir / "zero.json").write_text('{"v": %s}' % tok)
        assert AV.strict_load(rdir / "zero.json") == {"v": 0.0}


def test_negative_rel_token_rejected_end_to_end(rdir):
    path = rdir / "p4_results.json"
    d = json.loads(path.read_text())
    d["E3_vs_replay_rel"]["ratio"] = "@@"
    path.write_text(json.dumps(d).replace('"@@"', "-1e-400"))
    with pytest.raises(ValueError, match="underflows"):
        AV.build(rdir)
    path.write_text(json.dumps(d).replace('"@@"', "0.0"))
    assert AV.build(rdir)["verdict"] == "AUDIT_FINDINGS_MAJOR"


def test_gate_rules_and_ledger_schema_enforced(rdir):
    bad = copy.deepcopy(AV.LEDGER)
    bad[0]["severity"] = "SEVERE"
    with pytest.raises(AssertionError):
        AV.build(rdir, bad)
    edit(rdir, "design_gate.json", lambda d: d["verdict_rules"].append("AUDIT_PASS"))
    with pytest.raises(AssertionError):
        AV.build(rdir)


def test_hygiene_no_banned_token():
    for p in sorted(HERE.iterdir()):
        if p.is_file() and p.suffix in (".py", ".json", ".md", ".tsv", ".txt"):
            assert BANNED not in p.read_text(), p.name
