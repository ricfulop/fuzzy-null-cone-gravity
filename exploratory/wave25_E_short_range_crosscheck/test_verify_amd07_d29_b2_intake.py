"""Pins for verify_amd07_d29_b2_intake: D29 B2 intake checks, and calcite #2148 / #2156, against matrix e8927e35.

Current facts are pinned directly. Each requirement the frozen code does not enforce is an xfail(strict=True):
a ship commit that implements it makes the test XPASS, which fails the suite until the marker is removed and
the probe is re-pinned at that commit.
"""

import ast
import pathlib

import pytest

import verify_amd07_d29_b2_intake as probe

GAP = "D29 requirement not enforced at matrix e8927e35 (_evaluate_b2_moritz_trilayers)"
GAP_TORSION = "reading of D29, not an explicit item: torsion metadata native and consistent (calcite #2156)"
GATE_SHA = "93481a493c6f70190436f3c4332e25ce3e244cb10c70bc1ba60fe3fdd37b7c42"
CLASSIFIER_SHA = "e37a1945e40d58078deebb9e7a5655c4e46fe4d543c342e195196c79d3454e69"
PINNED_GATE = "e8a5632959c6b5b429e49e127b158a62ad6b553a68852393c6653b1ac22b93d0"
PINNED_CLASSIFIER = "e8ba7b61faa771604b40e1cb80de76cb6a53dd4fcefa4e1a2e9a901ab3dc88e7"
B_TAG = "KS_74_4_05"
A_TAG = "KS_75_3_08"
GEOMETRY_SUFFIXES = {
    "parity_boolean",
    "parity_three_entries",
    "parity_nonbinary",
    "target_ray_fractional",
    "fan_digest_malformed",
    "fan_digest_key_vs_provenance",
    "S_type_key_vs_top_level",
}
SECOND_KEY_SUFFIXES = {"parity_three_entries", "parity_nonbinary", "target_ray_fractional", "fan_digest_malformed"}
MALFORMED_TORSION = ("index_bool_true", "index_float_1p9", "torsion_string_false", "torsion_int_1")


@pytest.fixture(scope="module")
def report():
    return probe.build_report()


def cases(report, prefix):
    return [c for c in report["cases"] if c["name"].startswith(prefix)]


def unmet(report, prefix):
    return [c["name"] for c in cases(report, prefix) if not c["met"]]


def find(report, name):
    return next(c for c in report["cases"] if c["name"] == name)


def test_probe_is_pinned_to_the_freeze_commit():
    assert probe.MATRIX_COMMIT == "e8927e35"
    assert probe.MATRIX_DIR == "exploratory/wave25_E_link4_inverse_filter_matrix"


def test_frozen_sources_and_live_inputs_pinned(report):
    assert report["pins"]["design_gate_sha256"] == GATE_SHA
    assert report["pins"]["classifier_sha256"] == CLASSIFIER_SHA
    assert report["pins"]["b1_handoff_sha256"] == probe.B1_SHA256
    assert report["pins"]["b1b_handoff_sha256"] == probe.B1B_SHA256
    assert report["pins"]["b1b_raw_handoff_sha256"] == probe.B1B_RAW_SHA256


def test_reproduce_pins_do_not_match_the_frozen_bytes(report):
    # Stale since the freeze: build_all() compares these two constants before it reads any data.
    rp = report["reproduce_pins"]
    assert rp["expected_gate_sha256"] == PINNED_GATE
    assert rp["expected_classifier_sha256"] == PINNED_CLASSIFIER
    assert rp["gate_pin_matches"] is False
    assert rp["classifier_pin_matches"] is False


def test_baseline_trilayer_row_accepted_with_live_counts(report):
    b = report["baseline"]
    assert b["status"] == "accepted"
    assert (b["marks_evaluated"], b["trilayer_pfv_appearances"], b["trilayer_distinct_flux"]) == (1, 2, 2)
    assert b["reconciled"] is True


def test_r5_top_level_native_bool_control_is_enforced(report):
    controls = cases(report, "R5_")
    assert len(controls) == 2
    assert all(c["met"] for c in controls)
    assert all("native bool" in c["outcome"]["message"] for c in controls)


def test_every_unmet_case_is_a_real_acceptance_not_a_probe_artefact(report):
    # A gap only means something if the defective input came back accepted, not rejected or errored.
    assert report["probe_errors"] == []
    assert {c["status"] for c in report["cases"] if not c["met"]} == {"accepted"}
    assert len(report["unmet"]) == 59


def test_live_census_b1(report):
    c = report["census"]["B1"]
    assert c["marks_evaluated"] == 9
    assert c["passing_witnesses"] == 72
    assert c["trilayer_pfv_appearances"] == 72
    assert c["trilayer_distinct_flux"] == 72
    assert c["distinct_mark_geometry_tuples"] == 9
    assert c["identical_5tuple_groups"] == []
    assert c["nested_o7_consistent_with_top"] is True
    assert c["upstream_dedup_merges"] == 0
    assert c["witness_components_not_native_int"] == 0
    assert c["witness_vectors_off_h21_minus"] == 0


def test_live_census_b1b(report):
    c = report["census"]["B1b"]
    assert c["marks_evaluated"] == 10
    assert c["passing_witnesses"] == 64
    assert c["trilayer_pfv_appearances"] == 64
    assert c["trilayer_distinct_flux"] == 32
    assert c["distinct_mark_geometry_tuples"] == 10
    assert c["identical_5tuple_groups"] == []
    assert c["nested_o7_consistent_with_top"] is True
    assert c["upstream_dedup_merges"] == 1
    assert c["witness_components_not_native_int"] == 0
    assert c["witness_vectors_off_h21_minus"] == 0


def test_raw_direct_b1b_keeps_both_alias_records_and_reports_one_shared_group(report):
    # Calcite #2400: the direct intake keeps 10 provenance records (no collapse), 9 distinct tuples, one shared group.
    c = report["raw_direct_b1b"]
    assert c["provenance_records_evaluated"] == 10
    assert c["distinct_geometry_tuples"] == 9
    assert c["shared_geometry_provenance_groups"] == [["KS_74_4_04", "KS_74_4_04_F0"]]
    assert c["upstream_dedup_merges"] == 0


def test_live_b2_rows_pair_source_ids_with_provenance_paths(report):
    # Calcite #2530: every B2-evaluated row pairs its source IDs with provenance paths by index.
    c = report["source_pairs_census"]
    assert c["rows"] == 10
    assert c["aligned"] == 10
    assert c["KS_74_4_04_pairs"] == [
        ["KS_74_4_04", "candidates[2]"],
        ["KS_74_4_04_F0", "candidates[2].f0_o7_disjoint_mark"],
    ]


def test_frozen_b2_marks_export_source_ids_but_no_provenance_paths(report):
    pairs = report["full_b1b_baseline"]["mark_pairs"]
    assert pairs and all(ids for _, ids, _ in pairs)
    assert all(paths is None for _, _, paths in pairs)


def test_live_geometry_census_is_19_of_19(report):
    assert report["geometry_census"]["B1"] == {"records": 9, "passing": 9}
    assert report["geometry_census"]["B1b_evaluated"] == {"records": 10, "passing": 10}


def test_live_torsion_census_is_29_of_29(report):
    t = report["torsion_census"]
    assert t["B1"] == {"records": 9, "passing": 9}
    assert t["B1b_evaluated"] == {"records": 10, "passing": 10}
    assert t["B1b_raw_records"] == {"records": 10, "passing": 10}


def test_template_b_is_the_calcite_row_and_its_baseline_is_accepted(report):
    tb = report["template_b"]
    assert tb["polytope_id"] == B_TAG
    assert (tb["mirror_lattice_index"], tb["mirror_torsion_free"]) == (1, True)
    assert tb["parity_t"] == [1, 1, 1, 1]
    assert tb["target_ray"] == 11
    b = report["baseline_template_b"]
    assert b["status"] == "accepted"
    assert (b["trilayer_pfv_appearances"], b["trilayer_distinct_flux"], b["distinct_geometry"]) == (3, 3, 1)
    assert b["reconciled"] is True


def test_calcite_2148_seven_geometry_mutations_accepted_on_template_b(report):
    names = {c["name"].removeprefix(f"R2b_b2_{B_TAG}_") for c in cases(report, f"R2b_b2_{B_TAG}_")}
    assert names == GEOMETRY_SUFFIXES
    assert all(find(report, f"R2b_b2_{B_TAG}_{s}")["status"] == "accepted" for s in names)


def test_calcite_2148_pairs_give_six_appearances_and_four_second_keys(report):
    pairs = {
        c["name"].removeprefix(f"R2b_b2_{B_TAG}_"): c["pairing"]
        for c in cases(report, f"R2b_b2_{B_TAG}_")
    }
    assert all(p["status"] == "accepted" and p["trilayer_pfv_appearances"] == 6 for p in pairs.values())
    assert {s for s, p in pairs.items() if p["distinct_geometry"] == 2} == SECOND_KEY_SUFFIXES


def test_calcite_2156_eight_malformed_torsion_probes_serialize_as_index1_torsion_true(report):
    names = [f"R2c_b2_{B_TAG}_{s}" for s in MALFORMED_TORSION] + [f"R2c_b1b_{s}" for s in MALFORMED_TORSION]
    for name in names:
        c = find(report, name)
        assert c["status"] == "accepted", name
        assert (c["outcome"]["exported_index"], c["outcome"]["exported_torsion_free"]) == (1, True), name
    assert {find(report, f"R2c_b1b_{s}")["outcome"]["all_torsion_free_index_1"] for s in MALFORMED_TORSION} == {True}


def test_contradictory_index2_torsion_true_is_accepted_on_both_paths(report):
    for name in (
        f"R2c_b2_{B_TAG}_contradiction_index",
        f"R2c_b2_{A_TAG}_contradiction_torsion",
        "R2c_b1b_contradiction_index",
    ):
        c = find(report, name)
        assert c["status"] == "accepted", name
        assert (c["outcome"]["exported_index"], c["outcome"]["exported_torsion_free"]) == (2, True), name
    # Raw B1b lowers its summary flag but still exports the contradiction.
    assert find(report, "R2c_b1b_contradiction_index")["outcome"]["all_torsion_free_index_1"] is False


def test_index2_template_serializes_the_same_malformed_inputs_differently(report):
    # The index-1 result above is a property of the KS_74_4_05 row, not of the mutations alone.
    pairs = {
        s: (
            find(report, f"R2c_b2_{A_TAG}_{s}")["outcome"]["exported_index"],
            find(report, f"R2c_b2_{A_TAG}_{s}")["outcome"]["exported_torsion_free"],
        )
        for s in MALFORMED_TORSION
    }
    assert pairs == {
        "index_bool_true": (1, False),
        "index_float_1p9": (1, False),
        "torsion_string_false": (2, True),
        "torsion_int_1": (2, True),
    }


def test_gate5_stays_open_in_every_accepted_probe(report):
    accepted = [c for c in report["cases"] if c["status"] == "accepted"]
    assert accepted
    assert all(c["outcome"]["gate_5_open"] is True for c in accepted)


@pytest.mark.xfail(strict=True, reason=GAP)
def test_d29_r1_o7_consistency_rejects_asymmetric_and_string_flags(report):
    assert unmet(report, "R1_") == []


@pytest.mark.xfail(strict=True, reason=GAP)
def test_d29_r2_identical_records_merge_once(report):
    assert unmet(report, "R2_identical") == []


@pytest.mark.xfail(strict=True, reason=GAP)
def test_d29_r2_conflicting_duplicates_rejected(report):
    assert unmet(report, "R2_conflicting") == []


def test_full_b1b_duplicate_is_double_counted_on_the_frozen_b2_path(report):
    # Calcite #2480: the frozen B2 path counts a duplicate row's PFV appearances again (64 -> 67); flux and geometry hold.
    assert report["full_b1b_baseline"]["marks_evaluated"] == 10
    assert report["full_b1b_baseline"]["trilayer_pfv_appearances"] == 64
    assert report["full_b1b_baseline"]["trilayer_distinct_flux"] == 32
    d = find(report, "R2_full_b1b_KS_74_4_05_duplicate_merges_to_64")["outcome"]
    assert d["marks_evaluated"] == 11
    assert d["trilayer_pfv_appearances"] == 67
    assert d["trilayer_distinct_flux"] == 32
    assert d["distinct_geometry"] == 10
    assert [sids for _, sids in d["mark_sources"]].count(["KS_74_4_05"]) == 2


@pytest.mark.xfail(strict=True, reason=GAP)
def test_d29_r2_full_b1b_duplicate_merges_to_64_and_keeps_source_id(report):
    assert unmet(report, "R2_full_b1b_KS_74_4_05_duplicate") == []


@pytest.mark.xfail(strict=True, reason=GAP)
def test_d29_r2_merge_preserves_source_id_provenance_pairs(report):
    assert unmet(report, "R2_pairs_") == []


def test_frozen_alias_control_is_accepted_as_a_separate_mark_with_ids_only(report):
    # The gap is a merge that does not happen, not a rejection: the frozen code accepts the alias and keeps it apart.
    o = find(report, "R2_pairs_full_b1b_KS_74_4_05_alias_merge")["outcome"]
    assert o["status"] == "accepted"
    assert (o["marks_evaluated"], o["trilayer_pfv_appearances"], o["trilayer_distinct_flux"]) == (11, 67, 32)
    assert [ids for _, ids, _ in o["mark_pairs"] if probe.ALIAS_CONTROL_ID in ids] == [[probe.ALIAS_CONTROL_ID]]
    assert all(paths is None for _, _, paths in o["mark_pairs"])


def test_pair_checker_passes_pair_preserving_merges_and_fails_separate_sorting():
    # Mutation control for the R2_pairs gap: the checker passes a pair-preserving merge in either input order
    # and rejects a merge whose IDs and paths were sorted separately, a dropped pair, or an IDs-only export.
    base = {"marks_evaluated": 10, "trilayer_pfv_appearances": 64, "trilayer_distinct_flux": 32}
    case = {
        "expect": "merge_once_pairs",
        "source_id": probe.TEMPLATE_B_ID,
        "expected_pairs": [(probe.TEMPLATE_B_ID, "candidates[0]"), (probe.ALIAS_CONTROL_ID, probe.ALIAS_CONTROL_PATH)],
    }
    k, a = probe.TEMPLATE_B_ID, probe.ALIAS_CONTROL_ID
    p0, p1 = "candidates[0]", probe.ALIAS_CONTROL_PATH

    def merged(ids, paths):
        return {"status": "accepted", **base, "mark_pairs": [["KS_74_4_05", ids, paths]]}

    assert probe.met(case, merged([k, a], [p0, p1]), base)
    assert probe.met(case, merged([a, k], [p1, p0]), base)
    assert not probe.met(case, merged([a, k], [p0, p1]), base)
    assert not probe.met(case, merged([k], [p0]), base)
    assert not probe.met(case, merged([k, a], None), base)


def test_frozen_matrix_output_cannot_tell_a_single_certificate_change_from_the_clean_row(report):
    # Calcite #2599, replicated at e8927e35: K_pub, p, N_matrix, Q_PFV and an all_pass contradiction leave the full
    # evaluated output unchanged, alone or beside the clean row. The K_std control changes the duplicate output only.
    census = report["witness_blindness_census"]
    for name in probe.WITNESS_MUTATIONS:
        assert census[name] == {
            "single_row": {"status": "accepted", "identical": True},
            "duplicate": {"status": "accepted", "identical": True},
        }, name
    assert census[probe.CONTROL_MUTATION] == {
        "single_row": {"status": "accepted", "identical": True},
        "duplicate": {"status": "accepted", "identical": False},
    }


@pytest.mark.xfail(strict=True, reason=GAP)
def test_d29_r2_conflicting_witness_duplicates_rejected(report):
    # Calcite #2599: a same-key duplicate that differs in any certificate field is a conflicting duplicate.
    assert unmet(report, "R2_conflict_witness_") == []


def test_frozen_b2_output_is_blind_to_the_f0_provenance_path_swap(report):
    # Calcite #2560: the Matrix never reads provenance paths, so a swap passes it; only upstream ID/path binding can reject it.
    assert report["f0_path_swap_census"] == {"status": "accepted", "identical_to_clean": True}


@pytest.mark.xfail(strict=True, reason=GAP)
def test_d29_r3_witness_components_strict_native_int(report):
    assert unmet(report, "R3_") == []


@pytest.mark.xfail(strict=True, reason=GAP)
def test_d29_r4_witness_vectors_length_equals_h21_minus(report):
    assert unmet(report, "R4_") == []


@pytest.mark.xfail(strict=True, reason=GAP)
def test_d29_r2b_geometry_key_shape_and_agreement_checked_before_dedup(report):
    assert unmet(report, "R2b_") == []


@pytest.mark.xfail(strict=True, reason=GAP_TORSION)
def test_r2c_torsion_metadata_native_and_consistent_on_both_paths(report):
    assert unmet(report, "R2c_") == []


@pytest.mark.xfail(strict=True, reason="reading of D29, not an explicit item: malformed witness entries rejected")
def test_r3b_malformed_witness_entry_rejected(report):
    assert unmet(report, "R3b_") == []


def test_probe_is_read_only_and_reads_sources_from_git():
    src = pathlib.Path(probe.__file__).read_text(encoding="utf-8")
    calls = {
        n.func.attr
        for n in ast.walk(ast.parse(src))
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute)
    }
    assert not calls & {"write_text", "write_bytes", "unlink", "rmtree", "mkdir", "touch", "rename", "remove"}
    assert '"show"' in src


def test_fast_fail_names_git_dir_when_the_matrix_commit_is_unreadable(tmp_path, monkeypatch):
    monkeypatch.setenv("GIT_DIR", str(tmp_path))  # an empty directory is not a repository
    with pytest.raises(RuntimeError, match="GIT_DIR"):
        probe.require_matrix_commit()
