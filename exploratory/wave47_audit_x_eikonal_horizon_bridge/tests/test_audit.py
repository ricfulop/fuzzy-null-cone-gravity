"""Audit tests of W47-XEIKONAL: committed results, verdict replay, probes, Lean record, scope and hygiene."""
from __future__ import annotations

import hashlib
import json
import re
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

import pytest

LANE = Path(__file__).resolve().parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import a_assemble_verdict as ASM  # noqa: E402
import audit_common as AC  # noqa: E402
import c_custody_replay as CC  # noqa: E402
import e3_rebuild as E3R  # noqa: E402
import hygiene as HY  # noqa: E402
import l_lean as LL  # noqa: E402
import s_static as SS  # noqa: E402

EXPECTED_RESULTS = sorted(["c_custody", "c_replay", "c_lean", "e1_rebuild", "e2_rebuild", "e3_rebuild", "p1_inherited",
                           "p2_dense", "p3_ceiling", "s_static", "r_report", "l_lean", "verdict_inputs",
                           "audit_summary", "verdict"])
EXPECTED_AMEND = sorted(["A.ceiling_horizon_conditional_bridge", "A.hardcoded_or_tautological_certification",
                         "A.inherited_w45_defects", "A.principal3d_counting_mismatch",
                         "A.regime_boundary_discontinuity", "A.report_number_mismatch"])
COMMITTED_PAIR = ["EIKONAL_UNITARY_BRIDGE_VERIFIED",
                  "SM48_ACV_EIKONAL_UNITARY_CAUSAL_EXTERIOR_AND_PRINCIPAL3D_BRIDGE_COMPATIBLE"]


def res(name: str) -> dict:
    return AC.load_strict_json(AC.RESULTS / f"{name}.json")


def test_frozen_task0_bytes() -> None:
    for rel in ("design_gate.json", "verdict.py", "tests/test_gate.py"):
        assert AC.git_blob(AC.TASK0_FREEZE, f"{AC.LANE_REL}/{rel}") == (LANE / rel).read_bytes(), rel


def test_result_files_exact_and_strict_json() -> None:
    assert sorted(p.stem for p in AC.RESULTS.glob("*.json")) == EXPECTED_RESULTS
    for p in AC.RESULTS.glob("*.json"):
        HY._strict_json(p)


def test_frozen_verdict_replays_from_inputs(tmp_path: Path) -> None:
    out = tmp_path / "verdict.json"
    proc = subprocess.run([sys.executable, "-I", "-B", str(LANE / "verdict.py"), str(AC.RESULTS / "verdict_inputs.json"),
                           str(out)], capture_output=True, text=True, env=AC.child_env(), check=False)
    assert proc.returncode == 0, proc.stderr
    assert out.read_bytes() == (AC.RESULTS / "verdict.json").read_bytes()


def test_verdict_amended_with_expected_triggers() -> None:
    v = res("verdict")
    assert v["verdict"] == "AMENDED"
    assert v["rule_applied"].startswith("2:")
    assert v["refute_triggers_fired"] == []
    assert sorted(v["amend_triggers_fired"]) == EXPECTED_AMEND
    assert len(v["notes_raised"]) == 8


def test_verdict_inputs_contract() -> None:
    vi = res("verdict_inputs")
    gate = AC.GATE
    assert vi["audited_final_commit"] == gate["audited"]["final_commit"]
    assert sorted(vi["scope_invariants"]) == sorted(gate["scope_invariants"])
    assert sorted(vi["refute_triggers"]) == sorted(gate["triggers"]["refute"])
    assert sorted(vi["amend_triggers"]) == sorted(gate["triggers"]["amend"])
    assert sorted(vi["notes"]) == sorted(gate["triggers"]["notes"])
    for block in ("scope_invariants", "refute_triggers", "amend_triggers", "notes"):
        assert all(type(x) is bool for x in vi[block].values()), block
    assert all(vi["scope_invariants"].values())


def test_w46_reducer_on_input_sets() -> None:
    sets = res("audit_summary")["input_sets"]
    assert sets["committed_pair"] == COMMITTED_PAIR
    for name in ("F1", "F2", "F3"):
        assert [sets[name]["w46_verdict"], sets[name]["w46_sub_verdict"]] == COMMITTED_PAIR, name
        assert sets[name]["differs_from_committed"] is False
    f4 = sets["F4"]
    assert f4["w46_verdict"] == "REFUTED" and f4["differs_from_committed"] is True
    assert f4["w46_reasons"] == ["e3_required_false:E3.species_bound_vs_area_exponent_compared"]
    rerun = AC.run_w46_verdict(AC.build_w46_inputs(f4["pillar_E1"], f4["pillar_E2"], f4["pillar_E3"]))
    assert rerun["verdict"] == "REFUTED"


def test_probe2_dense_grid_and_splices() -> None:
    p2 = res("p2_dense")
    assert (p2["n_points"], p2["n_grid_points"], p2["n_dense_points"]) == (3388, 264, 3124)
    s = p2["summary"]
    assert s["one_sided"] == [] and s["confirmed"] == []
    assert all(v == [] for v in s["resolved_by_variant"].values())
    assert all(p2["F2_flags"].values()) and all(p2["F3_flags_rebuild_resolved"].values())
    assert s["evaluator_agreement"]["mode_mismatch"] == 0
    assert s["evaluator_agreement"]["min_delay_rel"] < 1e-8
    b = p2["boundaries"]
    assert b["n_pairs"] == 110 and b["n_pairs_with_jump"] == 110
    assert b["tail_switch_inside_R_s_10R_s"] == 0 and b["min_tail_switch_over_Rs"] > 10.0
    assert b["rebuild_agrees_on_jump_points"] is True
    worst = max(d["drop"] for pr in b["pairs"] for d in pr["w46_drops"])
    assert 0.16 < worst < 0.162
    assert p2["A_evaluator_dense_artifact"] is False and p2["A_regime_boundary_discontinuity"] is True


def test_probe3_ceiling_and_empty_subdominance_set() -> None:
    p3 = res("p3_ceiling")
    probe = AC.GATE["probes"]["P3_tightened_ceiling"]
    assert p3["source_ceilings"]["sm48"]["lambda_over_M_P"] == probe["lambda_SM48_over_M_P"]
    assert p3["source_ceilings"]["nf48"]["lambda_over_M_P"] == probe["lambda_Nf48_over_M_P"]
    assert all(p3["gate_match"][k] for k in ("M_P_conversion_ok", "nf48_matches_gate", "sm48_matches_gate"))
    d = p3["derived"]
    assert d["subdominance_set_empty"] is True and d["A_min_32pi2_over_lambda2"] > d["largest_W45_ladder_area"]
    assert d["species_cell_below_200ln2"] is False and 480.0 < d["area_headroom"] < 481.0
    assert d["n_cell_SM48_at_2_24_and_2_23"] == [256, 144]
    assert 0.83 < d["alpha_cg_SM48_at_2_24"] < 0.831
    assert p3["F4_E3_flags"]["E3.species_bound_vs_area_exponent_compared"] is False
    assert p3["w46_reducer_F4"]["verdict"] == "REFUTED"


def test_probe1_static_lines_and_repaired_model() -> None:
    p1 = res("p1_inherited")
    assert p1["A_inherited_w45_defects_static"] is True and p1["static"]["all_patterns_found"] is True
    lines = {r["id"]: r["lines"] for r in p1["static"]["rows"]}
    assert lines["prefactor.psipsi_pp"] == [303] and lines["prefactor.psipsi_pm"] == [304]
    assert lines["prefactor.gpsi_12"] == [305] and lines["prefactor.gpsi_32"] == [306]
    assert lines["prefactor_sign.gg_to_psi_pm"] == [309]
    assert p1["static"]["d2_sign_consumed_by_w46"] is False
    assert all(p1["F3_grid"]["threshold_flags"].values()) and p1["F3_grid"]["resolved_violations"] == []
    assert 0.036 < p1["max_channel_rel_change_F1_to_F3"]["psipsi_pp"] < 0.037
    assert p1["float64_kernel"]["max_rel_change_of_w46_contact_phase"] < 1e-10


def test_report_audit_findings() -> None:
    rr = res("r_report")
    assert rr["n_numbers_checked"] == 207
    assert sorted(rr["numeric_mismatches"]) == ["E1.shapiro", "E3.alpha_cg_first"]
    assert {m["id"]: m["line"] for m in rr["mismatch_details"]} == {"E1.shapiro": 43, "E3.alpha_cg_first": 108}
    assert rr["probe2_available"] is True and rr["qualitative_contradicted"] == []
    assert rr["A_report_number_mismatch"] is True


def test_static_findings_cover_reducer_flags() -> None:
    st = res("s_static")
    assert st["A_hardcoded_or_tautological_certification"] is True
    assert len(st["flags_hit_consumed_by_w46_reducer"]) == 8
    ids = {f["id"]: f["lines"] for f in st["hardcoded_or_tautological"]}
    assert ids["H3.elastic_identity"] == [747, 748] and ids["H9.reproduce_pass_literal"] == [179, 197]


def test_lean_certificate_record_matches_source() -> None:
    rec = res("l_lean")
    src = (LANE / LL.LEAN_REL).read_bytes()
    assert rec["lean_file_sha256"] == hashlib.sha256(src).hexdigest()
    assert all(rec["conditions"].values())
    assert rec["theorem_count"] == 30 and rec["mutations_total"] == rec["mutations_rejected"] == len(LL.MUTATIONS)
    assert set(rec["axioms_used"]) <= LL.ALLOWED_AXIOMS and rec["warnings"] == [] and rec["errors"] == []
    assert rec["lean_version"].startswith("4.36.0+")


def test_lean_mutations_hit_code_once() -> None:
    src = (LANE / LL.LEAN_REL).read_text(encoding="utf-8")
    code = LL.strip_comments(src)
    for name, target, repl in LL.MUTATIONS:
        assert src.count(target) == 1, name
        assert code.count(target) == 1, name
        assert target != repl, name


def test_lean_constants_match_gate_and_results() -> None:
    src = (LANE / LL.LEAN_REL).read_text(encoding="utf-8")
    lam4 = Fraction(1943270798886, 10 ** 14)
    lam1 = Fraction(16465215319891, 10 ** 14)
    assert "def lam4 : Rat := 1943270798886 / 100000000000000" in src
    assert "def lam1 : Rat := 16465215319891 / 100000000000000" in src
    assert float(lam4) == AC.GATE["probes"]["P3_tightened_ceiling"]["lambda_SM48_over_M_P"]
    assert float(lam1) == res("e3_rebuild")["F1"]["lambda_SM48_over_M_P"]
    pi_lo, pi_hi = Fraction(314159, 100000), Fraction(31416, 10000)
    a_lo, a_hi = 8 * pi_lo / lam4 ** 2, 8 * pi_hi / lam4 ** 2
    assert int(2 ** 24 / a_hi) == int(2 ** 24 / a_lo) == 252
    assert int(2 ** 23 / a_hi) == int(2 ** 23 / a_lo) == 126
    assert res("p3_ceiling")["derived"]["alpha_cg_SM48_at_2_24"] < 0.9
    assert 32 * Fraction(98696, 10000) / lam4 ** 2 > 65536
    assert 8192 < 32 * Fraction(98696, 10000) / lam1 ** 2 < 16384


def test_scope_scans_clean() -> None:
    assert ASM.scope_imports()["ok"]
    assert ASM.scope_network()["ok"]
    assert ASM.scope_claims()["ok"]
    assert ASM.scope_regulators()["ok"]
    assert ASM.scope_refuted_citation()["ok"]
    assert ASM.scope_baseline()["ok"]
    assert ASM.scope_files()["ok"]


def test_cheap_stages_replay_byte_identically() -> None:
    for name, func in (("s_static", SS.run), ("c_custody", CC.custody), ("e3_rebuild", E3R.run)):
        assert AC.dumps_strict(func()) == (AC.RESULTS / f"{name}.json").read_text(encoding="utf-8"), name


def test_hygiene_lane_and_mirror() -> None:
    out = HY.check(include_mirror=True)
    assert all(out["checks"].values()), {k: v for k, v in out["offenders"].items() if v}
    assert out["fonts_seen"] and set(out["fonts_seen"]) <= HY.ALLOWED_FONTS
    assert len(out["figure_stems"]) == 5


def test_report_readme_and_decisions() -> None:
    report = (LANE / "report.md").read_text(encoding="utf-8")
    assert "**Frozen verdict: `AMENDED`**" in report and "## Honest Open Limits" in report
    for trig in EXPECTED_AMEND:
        assert trig in report, trig
    for fig in re.findall(r"\]\((figures/[^)]+)\)", report):
        assert (LANE / fig).exists(), fig
    assert len(re.findall(r"\]\((figures/[^)]+\.png)\)", report)) == 5
    rows = [ln for ln in (LANE / "decisions.tsv").read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert len(rows) == len(set(rows)) and len({len(r.split("\t")) for r in rows}) == 1
    assert (LANE / "README.md").exists()


@pytest.mark.parametrize("name", ["c_custody", "c_replay", "c_lean"])
def test_custody_and_replay_conditions(name: str) -> None:
    doc = res(name)
    if name == "c_custody":
        assert doc["custody_breach"] is False and all(doc["condition_ok"].values())
    elif name == "c_replay":
        assert all(doc["faithful_clone"]["conditions"].values())
        assert doc["faithful_clone"]["pytest"]["counts"]["passed"] == 34
        assert not all(doc["main_clone"]["conditions"].values())
    else:
        assert all(doc["conditions"].values()) and doc["mutations_rejected"] == 20 and doc["theorem_count"] == 38
