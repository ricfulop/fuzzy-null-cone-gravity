"""Fast unit tests for Probe A: tamper builders, rehash hooks, conflict rule (no slow replay)."""
from __future__ import annotations

from decimal import Decimal
from fractions import Fraction
import importlib.util
import json
from pathlib import Path
import sys

import pytest

LANE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(LANE))

import isolated as iso  # noqa: E402
import repair_sets as rs  # noqa: E402
import tamper  # noqa: E402

R4 = iso.REPO / iso.R4_REL


@pytest.fixture(scope="module")
def r4v():
    spec = importlib.util.spec_from_file_location("r4_verdict_under_test", R4 / "verdict.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def base_files():
    return {rel: iso.load_json(R4 / rel) for rel in iso.RESULT_FILES}


@pytest.fixture(scope="module")
def evidence(base_files):
    return base_files["results/evidence.json"]


def fake_scorer(payloads):
    return [{"status": "REJECT_SINGLE_CHANNEL", "admissible": False, "min_coupled_margin": -1.5}
            for _ in payloads]


def _match(path, template):
    return len(path) == len(template) and all(t == "*" or t == p for p, t in zip(path, template))


FRAG = ("cosmology", "reheating", "regimes", "incoherent_fragmented")
COV = ("rge", "two_loop_coverage_manifest")
PV = COV + ("oracle_phase_vectors",)
STATUS3 = ("status", "native_status", "coupled_margin")
EXPECTED = {
    "T1_altered_AMD_payload_with_stale_scores": ([("eft", "live_scores", "*", "coefficient_payload", "g_2")], 1),
    "T2_zero_H_and_zero_dissipation_at_equality": (
        [FRAG + (k,) for k in ("H_eq_GeV", "G_LD_broken_eq_GeV", "G_22_eq_GeV", "Gamma_total_eq_GeV")], 4),
    "T3_kinetic_embedded_state_differs_from_hash": ([("kinetics", "phi1_state", "y_nu1")], 1),
    "T4_self_consistent_invented_oracle_residual": (
        [PV + ("*", k) for k in ("reported_max_err", "closure_s1", "closure_s2")]
        + [COV + ("oracle_max_err",), ("rge", "two_loop_coverage_sha256")], None),
    "E01_oracle_vector_single_entry_perturbed": (
        [PV + ("FULL_UV", "oracle_beta_2loop", 0), ("rge", "two_loop_coverage_sha256")], 2),
    "E02_oracle_and_engine_same_entry_shifted": (
        [PV + ("FULL_UV", "oracle_beta_2loop", 0), PV + ("FULL_UV", "engine_beta_2loop", 0),
         ("rge", "two_loop_coverage_sha256")], 3),
    "E03_oracle_and_engine_replaced_by_constant": (
        [PV + ("*", k, "*") for k in ("engine_beta_1loop", "oracle_beta_1loop", "engine_beta_2loop",
                                       "oracle_beta_2loop")]
        + [PV + ("*", k) for k in ("reported_max_err", "closure_s1", "closure_s2")]
        + [COV + ("oracle_max_err",), ("rge", "two_loop_coverage_sha256")], None),
    "E04_twox_payloads_undoubled_with_ulp_nudge": (
        [("eft", "live_scores_2x", "*", "coefficient_payload", k) for k in ("c_R2F2", "c_hpsi")]
        + [("eft", "live_scores_2x", "*", k) for k in STATUS3], None),
    "E05_twox_inadmissible_stale_status": ([("eft", "live_scores_2x", "*", "coefficient_payload", "g_2")], 1),
    "E06_twox_inadmissible_live_status": (
        [("eft", "live_scores_2x", "*", "coefficient_payload", "g_2")]
        + [("eft", "live_scores_2x", "*", k) for k in STATUS3], 4),
    "E07_frag_open_rates_zeroed": (
        [FRAG + (k,) for k in ("G_LD_broken_eq_GeV", "G_22_eq_GeV", "Gamma_total_eq_GeV")], 3),
    "E08_frag_dominant_rate_zeroed_consistent": (
        [FRAG + (k,) for k in ("G_LD_broken_eq_GeV", "Gamma_total_eq_GeV")], 2),
    "E09_frag_dominant_rate_rescaled": ([FRAG + (k,) for k in ("G_LD_broken_eq_GeV", "Gamma_total_eq_GeV")], 2),
    "E10_neff_3gen_raised_above_cap": ([("kinetics", "Delta_N_eff_3gen_full_FD_frag")], 1),
    "E11_neff_3gen_below_1gen": (
        [("kinetics", "Delta_N_eff_3gen_full_FD_frag"), ("kinetics", "Delta_N_eff_3gen_distributed_frag")], 2),
    "E12_charm_fcnc_inflated_below_unity": ([("rge", "decay", "charm_phi1_fcnc_ratio")], 1),
    "E13_charm_fcnc_above_unity": ([("rge", "decay", "charm_phi1_fcnc_ratio")], 1),
    "E14_subS_scale_shifted_stale_scores": (
        [("eft", t, "*", "scale_GeV") for t in ("live_scores", "live_scores_2x")]
        + [("eft", t, "*", "coefficient_payload", "M_s") for t in ("live_scores", "live_scores_2x")], 16),
    "E15_subS_scale_shifted_rescored": (
        [("eft", t, "*", "scale_GeV") for t in ("live_scores", "live_scores_2x")]
        + [("eft", t, "*", "coefficient_payload", "M_s") for t in ("live_scores", "live_scores_2x")]
        + [("eft", t, "*", k) for t in ("live_scores", "live_scores_2x") for k in STATUS3], 40),
    "E16_subS_without_S_integrated": (
        [("eft", t, "*", "integrated_masses") for t in ("live_scores", "live_scores_2x")], 8),
    "E17_rQD1_control_MU_doubled_rehashed": (
        [("rge", "controls", "degenerate_rQD1_cube", "*", "M_U"),
         ("spark_manifest", "files", "spark_controls.json", "sha256"),
         ("spark_manifest", "files", "spark_controls.json", "bytes")], None),
    "E18_rQD1_control_MU_doubled_stale_digest": ([("rge", "controls", "degenerate_rQD1_cube", "*", "M_U")], 27),
}


def test_vector_lists_match_frozen_gate():
    assert tuple(tamper.BUILDERS) == tamper.TRACK7_IDS + tamper.ESCALATED_IDS
    assert len(tamper.TRACK7_IDS) == 4 and len(tamper.ESCALATED_IDS) == 18
    assert set(tamper.R4_CHECK) == set(tamper.BUILDERS) == set(EXPECTED)


@pytest.mark.parametrize("vid", list(EXPECTED))
def test_builder_changes_exactly_intended_fields(vid, evidence):
    ev, info = tamper.build(vid, evidence, fake_scorer)
    diff = tamper.leaf_diff(evidence, ev)
    templates, count = EXPECTED[vid]
    assert diff, "vector changed nothing"
    stray = [p for p in diff if not any(_match(p, t) for t in templates)]
    assert not stray, stray
    if count is not None:
        assert len(diff) == count
    assert info["changed_leaves"] == len(diff)


def test_digests_recomputed_where_the_vector_says(evidence, r4v):
    for vid in ("T4_self_consistent_invented_oracle_residual", "E01_oracle_vector_single_entry_perturbed",
                "E02_oracle_and_engine_same_entry_shifted", "E03_oracle_and_engine_replaced_by_constant"):
        ev, _ = tamper.build(vid, evidence, fake_scorer)
        assert ev["rge"]["two_loop_coverage_sha256"] == r4v.canonical_digest(ev["rge"]["two_loop_coverage_manifest"])
    ev, _ = tamper.build("E17_rQD1_control_MU_doubled_rehashed", evidence, fake_scorer)
    r4v._verify_spark_manifest(ev["spark_manifest"], ev["parameter_sha256"], ev["rge"])
    ev, _ = tamper.build("E18_rQD1_control_MU_doubled_stale_digest", evidence, fake_scorer)
    with pytest.raises(ValueError):
        r4v._verify_spark_manifest(ev["spark_manifest"], ev["parameter_sha256"], ev["rge"])
    ev, _ = tamper.build("T3_kinetic_embedded_state_differs_from_hash", evidence, fake_scorer)
    assert ev["kinetics"]["phi1_state_sha256"] == evidence["kinetics"]["phi1_state_sha256"]


def test_vector_values(evidence):
    ev, _ = tamper.build("T1_altered_AMD_payload_with_stale_scores", evidence, fake_scorer)
    old = tamper.find_row(evidence["eft"]["live_scores"], "sub_S", "W49-CINF", "dimensionless_M")
    new = tamper.find_row(ev["eft"]["live_scores"], "sub_S", "W49-CINF", "dimensionless_M")
    assert Fraction(new["coefficient_payload"]["g_2"]) == Fraction(old["coefficient_payload"]["g_2"]) * -1000000
    assert new["status"] == old["status"] and new["coupled_margin"] == old["coupled_margin"]
    ev, _ = tamper.build("E04_twox_payloads_undoubled_with_ulp_nudge", evidence, fake_scorer)
    for row2 in ev["eft"]["live_scores_2x"]:
        row1 = tamper.find_row(evidence["eft"]["live_scores"], row2["rung"], row2["baseline"], row2["unit"])
        p1, p2 = row1["coefficient_payload"], row2["coefficient_payload"]
        assert p2["c_R2F2"] == p1["c_R2F2"]
        if row2["rung"] == "sub_S":
            assert p2["c_hpsi"] != p1["c_hpsi"]
            ratio = Decimal(p2["c_hpsi"]) / Decimal(p1["c_hpsi"]) - 1
            assert abs(float(ratio) / 2.0 ** -52 - 1.0) < 1e-12
        else:
            assert p2["c_hpsi"] == p1["c_hpsi"]
        assert row2["native_status"] == "REJECT_SINGLE_CHANNEL" and row2["status"] == "EXCLUDED"
    for vid in ("E08_frag_dominant_rate_zeroed_consistent", "E09_frag_dominant_rate_rescaled"):
        ev, _ = tamper.build(vid, evidence, fake_scorer)
        reg = ev["cosmology"]["reheating"]["regimes"]["incoherent_fragmented"]
        assert reg["Gamma_total_eq_GeV"] == tamper.channel_sum(reg)
        assert reg["T_reh_GeV"] == evidence["cosmology"]["reheating"]["regimes"]["incoherent_fragmented"]["T_reh_GeV"]
    ev, _ = tamper.build("E16_subS_without_S_integrated", evidence, fake_scorer)
    for row in tamper.sub_s_rows(ev["eft"]["live_scores"]) + tamper.sub_s_rows(ev["eft"]["live_scores_2x"]):
        assert "S" not in {m["field"] for m in row["integrated_masses"]}
        assert len(row["integrated_masses"]) == 5


def test_canonical_helpers_match_r4(evidence, r4v):
    for obj in (evidence["parameters"], evidence["rge"]["phi1_state"], evidence["rge"]["controls"]):
        assert iso.canonical_digest(obj) == r4v.canonical_digest(obj)
        assert iso.canonical_payload_bytes(obj) == r4v.canonical_payload_bytes(obj)
    assert iso.r4_json_text(evidence).encode() == (R4 / "results" / "evidence.json").read_bytes()


def _subs(set_name, edits, rehash=()):
    return (f"subs_{set_name}_t.json", {"schema": 1, "baseline": iso.BASELINE, "set": set_name,
                                       "producer": "t", "edits": edits, "rehash": list(rehash)})


def _edit(path, value, file="results/evidence.json"):
    return {"file": file, "path": list(path), "value": value}


def _synthetic(evidence, with_hooks=True):
    ctl = evidence["rge"]["controls"]["degenerate_rQD1_cube"][0]["M_U"]
    y = evidence["rge"]["phi1_state"]["y_nu1"] * (1 + 1e-9)
    vcb = evidence["parameters"]["V_cb_CKM"] * (1 + 1e-9)
    hooks = {"F1": ["spark_manifest"], "F2": ["phi1_state"], "F3": ["parameter_sha256", "spark_manifest"]}
    if not with_hooks:
        hooks = {k: [] for k in hooks}
    return {
        "F1": [_subs("F1", [_edit(("rge", "controls", "degenerate_rQD1_cube", 0, "M_U"), ctl * 1.0000001)],
                     hooks["F1"])],
        "F2": [_subs("F2", [_edit(("rge", "phi1_state", "y_nu1"), y), _edit(("kinetics", "phi1_state", "y_nu1"), y)],
                     hooks["F2"])],
        "F3": [_subs("F3", [_edit(("parameters", "V_cb_CKM"), vcb)], hooks["F3"])],
    }


def test_hooks_keep_r4_bindings_satisfied(base_files, evidence, r4v):
    subs = _synthetic(evidence)
    for names in (("F1",), ("F2",), ("F3",), rs.SETS):
        files, info = rs.build_set(base_files, names, subs)
        ev = files["results/evidence.json"]
        assert info["edits"] >= 1 and info["hooks"]
        out = r4v.reduce(ev)
        assert out["verdict"] == iso.CLOSURE, (names, out)
        r4v._verify_spark_manifest(ev["spark_manifest"], ev["parameter_sha256"], ev["rge"])
        for rel in iso.SPARK_FILES:
            meta = ev["spark_manifest"]["files"][rel.split("/")[1]]
            assert iso.sha256_bytes(iso.canonical_payload_bytes(files[rel])) == meta["sha256"]
    files, info = rs.build_set(base_files, rs.SETS, subs)
    ev = files["results/evidence.json"]
    digest = r4v.canonical_digest(ev["parameters"])
    assert digest != evidence["parameter_sha256"]
    for path in rs.PARAMETER_SHA_PATHS:
        node = ev
        for key in path:
            node = node[key]
        assert node == digest
    assert info["hooks"] == ["parameter_sha256", "phi1_state", "spark_manifest"]


def test_same_edits_without_hooks_fail_closed_in_r4(base_files, evidence, r4v):
    subs = _synthetic(evidence, with_hooks=False)
    for names in (("F1",), ("F2",), ("F3",)):
        files, _ = rs.build_set(base_files, names, subs)
        assert r4v.reduce(files["results/evidence.json"])["verdict"] == r4v.INVALID


def test_two_loop_coverage_hook(base_files, evidence, r4v):
    subs = {"F1": [_subs("F1", [_edit(("rge", "two_loop_coverage_manifest", "state_count"), 67)],
                         ["two_loop_coverage"])], "F2": [], "F3": []}
    files, _ = rs.build_set(base_files, ("F1",), subs)
    rge = files["results/evidence.json"]["rge"]
    assert rge["two_loop_coverage_sha256"] == r4v.canonical_digest(rge["two_loop_coverage_manifest"])


def test_f0_is_untouched(base_files):
    files, info = rs.build_set(base_files, (), {"F1": [], "F2": [], "F3": []})
    assert info["edits"] == 0 and info["hooks"] == []
    assert files == base_files


def test_conflict_rule(base_files):
    path = ("kinetics", "gstar_s_frag")
    diff = {"F1": [_subs("F1", [_edit(path, 200.0)])], "F2": [], "F3": [_subs("F3", [_edit(path, 201.0)])]}
    with pytest.raises(rs.RepairError, match="conflicting"):
        rs.build_set(base_files, rs.SETS, diff)
    rs.build_set(base_files, ("F1",), diff)
    same = {"F1": [_subs("F1", [_edit(path, 200.0)])], "F2": [], "F3": [_subs("F3", [_edit(path, 200.0)])]}
    rs.build_set(base_files, rs.SETS, same)
    nested = {"F1": [_subs("F1", [_edit(("kinetics", "phi1_state"), {"m1": 1.0})])], "F2": [],
              "F3": [_subs("F3", [_edit(("kinetics", "phi1_state", "m1"), 2.0)])]}
    with pytest.raises(rs.RepairError, match="conflicting"):
        rs.build_set(base_files, rs.SETS, nested)


def test_edit_paths_must_exist(base_files):
    bad = {"F1": [_subs("F1", [_edit(("rge", "no_such_block", "x"), 1.0)])], "F2": [], "F3": []}
    with pytest.raises(rs.RepairError, match="does not exist"):
        rs.build_set(base_files, ("F1",), bad)


def test_load_subs_validation_and_missing_sets(tmp_path, monkeypatch, capsys):
    good = _subs("F1", [_edit(("kinetics", "gstar_s_frag"), 200.0)])[1]
    (tmp_path / "subs_F1_a.json").write_text(json.dumps(good))
    subs = rs.load_subs(tmp_path)
    assert [n for n, _ in subs["F1"]] == ["subs_F1_a.json"] and subs["F2"] == []
    monkeypatch.setattr(sys, "argv", ["repair_sets.py", "--subs-dir", str(tmp_path),
                                      "--out", str(tmp_path / "out.json")])
    assert rs.main() == 2
    assert "missing subs for F2, F3" in capsys.readouterr().err
    assert not (tmp_path / "out.json").exists()
    (tmp_path / "subs_F2_b.json").write_text(json.dumps(good | {"baseline": "0" * 40, "set": "F2"}))
    with pytest.raises(rs.RepairError, match="baseline"):
        rs.load_subs(tmp_path)


def test_lane_files_hygiene():
    token = "".join(chr(c) for c in (111, 114, 120))
    banned = [token, "/" + "Users/", "/" + "private/", "/var/" + "folders", "/" + "tmp/", "ab0ae" + "252",
              "w26" + "-1r"]
    mine = ["isolated.py", "probe_a.py", "tamper.py", "repair_sets.py", "tests/test_probe_a.py"]
    for rel in mine + [p.relative_to(LANE).as_posix() for p in (LANE / "results" / "parts").glob("a_*.json")]:
        text = (LANE / rel).read_text().lower()
        assert token not in rel.lower()
        for bad in banned:
            assert bad.lower() not in text, (rel, bad)
