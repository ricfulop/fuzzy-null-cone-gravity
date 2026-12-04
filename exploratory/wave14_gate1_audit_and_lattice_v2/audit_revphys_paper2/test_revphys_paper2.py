"""Tests for the cross-family audit of commit d0e2d6f (Wave 12 Reverse-Physics lattice + Paper II v0.5.3).

Run from this folder:
    python3 -m pytest -p no:cacheprovider -q test_revphys_paper2.py

What is live: the Lean base compile, 13 auditor probe theorems, 12 Lean mutation negative controls,
the Wave 12 driver, RAD Gate 6 and its bypasses, all headline numbers, one Paper II verification
script, a two-pass PDF build, the three-branch split and the paper2-only recipe (throwaway clones).
What is recorded: the 40-minute Paper II suite. Its counts are checked against the sidecar record.

Git in the shared worktree is limited to show / log / diff / archive. The paper2-only recipe is
only ever pointed at throwaway clones under a temporary directory.
"""
from __future__ import annotations

import sys

sys.dont_write_bytecode = True

import json
import math
import re
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import probes_revphys_paper2 as P  # noqa: E402

FINDINGS_MD = HERE / "findings_revphys_paper2.md"
DECISIONS_TSV = HERE / "decisions_revphys_paper2.tsv"
EXPECTED_FILES = {
    "decisions_revphys_paper2.tsv",
    "findings_revphys_paper2.md",
    "paper2_only_cherry_pick_recipe.sh",
    "paper2_suite_run_record.json",
    "probes_revphys_paper2.py",
    "probes_revphys_paper2_results.json",
    "test_revphys_paper2.py",
}


# ----------------------------------------------------------------------------------------------
# Fixtures
# ----------------------------------------------------------------------------------------------
def _strict_load(path: Path):
    def reject(token):
        raise ValueError(f"non-RFC-8259 constant {token!r} in {path.name}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=reject)


def _same(a, b, path="") -> list[str]:
    """Recursive comparison with a relative tolerance of 1e-9 on floats. Returns differing paths."""
    if isinstance(a, dict) and isinstance(b, dict):
        out = [f"{path}/{k} (key only on one side)" for k in sorted(set(a) ^ set(b))]
        for k in sorted(set(a) & set(b)):
            out += _same(a[k], b[k], f"{path}/{k}")
        return out
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return [f"{path} (length {len(a)} vs {len(b)})"]
        out = []
        for i, (x, y) in enumerate(zip(a, b)):
            out += _same(x, y, f"{path}/{i}")
        return out
    if isinstance(a, bool) or isinstance(b, bool):
        return [] if a is b else [f"{path} ({a!r} vs {b!r})"]
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        return [] if math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-12) else [f"{path} ({a!r} vs {b!r})"]
    return [] if a == b else [f"{path} ({a!r} vs {b!r})"]


@pytest.fixture(scope="session", autouse=True)
def _no_bytecode_left_behind():
    yield
    cache = HERE / "__pycache__"
    if cache.is_dir():
        for f in cache.iterdir():
            if f.suffix == ".pyc":
                f.unlink()
        if not any(cache.iterdir()):
            cache.rmdir()


@pytest.fixture(scope="session")
def tracked_changes_at_start():
    return P.sgit("diff", "--name-only", "HEAD")


@pytest.fixture(scope="session")
def ctx(tracked_changes_at_start):
    c = P.Ctx()
    yield c
    c.close()


@pytest.fixture(scope="session")
def recorded():
    return _strict_load(P.RESULTS_JSON)


@pytest.fixture(scope="session")
def lean_live(ctx):
    return P.probe_lean(ctx)


@pytest.fixture(scope="session")
def python_live(ctx):
    return P.probe_python(ctx)


@pytest.fixture(scope="session")
def paper2_live(ctx):
    return P.probe_paper2(ctx, with_pdf=True)


@pytest.fixture(scope="session")
def hygiene_live():
    return P.probe_hygiene()


@pytest.fixture(scope="session")
def split_live(ctx):
    return P.probe_split_and_recipe(ctx)


@pytest.fixture(scope="session")
def findings_text():
    return FINDINGS_MD.read_text(encoding="utf-8")


# ----------------------------------------------------------------------------------------------
# A. Lean lattice
# ----------------------------------------------------------------------------------------------
def test_lean_file_compiles_clean_with_17_standard_axiom_lines(lean_live):
    comp = lean_live["base"]["compile"]
    assert comp["returncode"] == 0
    assert comp["error_count"] == 0 and comp["warning_count"] == 0
    assert comp["print_axioms_lines"] == 17
    assert comp["with_propext_quot_sound"] == 10 and comp["axiom_free"] == 7
    assert comp["all_standard"] is True
    assert lean_live["base"]["public_theorems"] == 17
    assert lean_live["base"]["private_theorems"] == 16
    assert lean_live["base"]["source_lines"] == 1115


def test_lean_file_has_no_escape_hatch_outside_comments(lean_live):
    hits = lean_live["base"]["escape_tokens_outside_comments"]
    assert set(hits) == {"sorry", "admit", "native_decide", "axiom", "opaque", "unsafe",
                         "implemented_by", "extern"}
    assert all(v == 0 for v in hits.values()), hits
    assert lean_live["base"]["escape_token_lines_in_raw_source"] == [3, 942]


def test_all_17_theorems_found_in_file_order_with_expected_lines(lean_live):
    rows = lean_live["base"]["theorems"]
    assert [r["name"] for r in rows] == [t[0] for t in P.THEOREMS]
    assert all(r["name_matches_file_order"] for r in rows)
    assert [r["line"] for r in rows] == [286, 324, 366, 421, 507, 563, 610, 746, 910, 920, 932, 943,
                                         952, 963, 992, 1018, 1080]
    assert all(r["axioms"] is not None for r in rows)
    tally = lean_live["base"]["class_tally"]
    assert tally == {"COND": 6, "COND+TBC": 1, "TBC": 6, "WIT": 3, "WIT+TBC": 1}


def test_true_by_construction_evidence_in_the_source(lean_live):
    s = lean_live["base"]["structural_checks"]
    assert s["T1_spin_cap_is_a_hypothesis"] is True                 # RPL-C1
    assert s["T8_second_conjunct_literal_present"] is True          # RPL-C2
    assert s["AssocRingOps_instances"] == 1 and s["AssocRingOps_instance_is_Int"] is True
    assert s["T7_mentions_Base4DQG"] is False                       # RPL-C3
    assert s["T7_discarded_hypotheses"] == 4
    assert s["pfaff_mentions_in_Base4DQG_and_UnifiedClosure"] == 0  # RPL-C4
    assert s["T15_first_conjunct_is_Iff_rfl"] is True
    assert s["T17_closed_by_decide"] is True                        # RPL-C5
    assert s["T17_let_bound_numerals"] == 6
    assert s["k_cl_mentions_in_UnifiedClosure"] == 1                # RPL-M1
    assert s["k_cl_only_as_nonnegativity"] is True
    assert s["T16_first_conjunct_rewrites_hypothesis"] is True      # RPL-M3
    assert s["regulator_tags_in_lean"] == 6                         # RPL-M2
    assert s["silenced_hypotheses_total"] == 9                      # RPL-m1


def test_auditor_probe_theorems_compile_with_standard_axioms(lean_live):
    probes = lean_live["auditor_probes"]
    assert probes["returncode"] == 0
    assert probes["error_count"] == 0 and probes["warning_count"] == 0
    assert probes["probe_count"] == 13 and probes["probes_with_axiom_report"] == 13
    assert probes["all_standard_axioms"] is True
    for name in (
        "probe_base4dqg_alone_does_not_derive_p1",               # RPL-C1
        "probe_finent_conjunct_is_hypothesis_free",              # RPL-C2
        "probe_int_instance_has_trivial_defect",                 # RPL-C2
        "probe_volume_vs_area_is_pure_arithmetic",               # RPL-C3
        "probe_static_sub10d_model_with_nonzero_alphaCS",        # RPL-C4
        "probe_alphaCS_gate_is_rfl",                             # RPL-C4
        "probe_ledger_accepts_other_literals",                   # RPL-C5
        "probe_sixth_free_direction_kBY",                        # RPL-C5
        "probe_kcl_is_unconstrained",                            # RPL-M1
        "probe_witnesses_violate_p2_ms_lock",                    # RPL-M1
        "probe_p2_ms_lock_forbids_T13_pair",                     # RPL-M1
        "probe_boolean_regulator_profile_not_injective",         # RPL-M2
        "probe_regulator_injectivity_from_tag_only",             # RPL-M2
    ):
        assert probes["probes"][name] is not None, name
        assert set(probes["probes"][name]) <= P.STANDARD_AXIOMS, name


def test_mutation_negative_controls_are_all_rejected_by_lean(lean_live):
    muts = lean_live["mutations"]
    assert len(muts) == len(P.MUTATIONS) == 12
    assert len(muts) >= 4
    for m in muts:
        assert m["anchor_count"] == 1, m
        assert m["returncode"] not in (0, None), m
        assert m["error_count"] >= 1 and m["rejected"] is True, m
    assert lean_live["mutations_rejected"] == 12
    covered = {m["name"].split("_")[0] for m in muts}
    assert covered == {"T1", "T2", "T6", "T7", "T8", "T9", "T12", "T13", "T14", "T16", "T17"}


def test_mutations_are_single_edits(ctx):
    src = ctx.lean_text()
    for name, old, new in P.MUTATIONS:
        assert src.count(old) == 1, name
        assert old != new and new not in src, name


# ----------------------------------------------------------------------------------------------
# B. Python driver and RAD Gate 6
# ----------------------------------------------------------------------------------------------
def test_headline_numbers_recomputed_independently(python_live):
    ln2 = math.log(2.0)
    lam, gamma = 2.888e-122, 0.2740668582
    r_cross = 3.0 / (4.0 * ln2)
    r_ds = math.sqrt(3.0 / lam)
    k_ds = 3.0 * math.pi / (lam * gamma)
    excess = 2.0 * (3.0 * math.log10(r_ds) - math.log10(6.0)) - math.log10(k_ds)
    assert abs(r_cross - 1.08202) < 5e-6
    assert abs(math.log10((4.0 / 3.0) * ln2 * r_ds) - 60.97) < 5e-3
    assert abs(excess - 241.42) < 5e-3
    assert abs(k_ds / 1.19074e123 - 1.0) < 5e-6
    n = python_live["independent_numbers"]
    assert math.isclose(n["R_cross_bit_per_planck_volume"], r_cross, rel_tol=1e-12)
    assert math.isclose(n["k_dS"], k_ds, rel_tol=1e-12)
    assert math.isclose(n["S4_End_excess_decades_over_k_dS"], excess, rel_tol=1e-12)
    assert abs(n["log10_volume_over_area_at_dS_grid_end"] - 60.974024) < 1e-5
    assert python_live["driver_constants_match_this_script"] is True


def test_convention_dependence_and_type_ii1_lower_bound_numbers(python_live):
    n = python_live["independent_numbers"]
    assert n["R_cross_nat_per_planck_volume"] == 0.75
    assert abs(n["R_cross_bit_per_cell_of_side_2lP"] - 6.0 / math.log(2.0)) < 1e-12
    assert abs(n["R_cross_bit_per_cell_of_side_2lP"] - 8.656) < 1e-3
    assert abs(n["ln_dim_H_S4_at_dS_nats"] - 419.6) < 0.1
    assert 119.0 < n["log10_S_dS_over_ln_dim_H_S4"] < 121.0
    t = n["typeII1_lower_bound_check"]
    assert abs(t["S_max_nats"] - 4.0 * math.pi) < 1e-12
    assert abs(t["S_phys_if_sum"] - (4.0 * math.pi - 20.0)) < 1e-12 and t["S_phys_if_sum"] < 0
    assert abs(t["minimum_trace_for_S_phys_nonnegative"] - math.exp(-4.0 * math.pi)) < 1e-18
    assert abs(t["driver_minimum_S_II1"] - math.log(0.05)) < 1e-12


def test_sympy_jacobian_rank_and_nullspace(python_live):
    j = python_live["sympy_jacobian"]
    assert j["rank"] == 2 and j["columns"] == 3
    assert j["nullspace_dimension"] == 1
    assert j["nullspace_vector"] == ["1", "1/2", "1"]
    assert j["rank_from_differentiating_the_closure_expressions"] == 2
    assert j["matrices_agree"] is True


def test_4x4_witness_defects_and_their_trivial_origin(python_live):
    w = python_live["witness_4x4"]
    assert w["defect_clean"] == 0.0
    assert abs(w["defect_tampered"] - 0.3997) < 5e-5
    assert w["abs_difference_from_closed_form"] < 1e-12
    assert abs(w["closed_form_0p65_times_0p55_times_sqrt_1p25"] - 0.65 * 0.55 * math.sqrt(1.25)) < 1e-15
    assert w["commutator_norm_Kx_good_with_P_uni"] == 0.0
    assert w["commutator_norm_Ky_good_with_P_uni"] == 0.0
    assert w["P_uni_diagonal"] == [1.0, 1.0, 0.0, 0.0]
    assert w["S_II1_max"] == 0.0 and abs(w["S_II1_min"] - math.log(0.05)) < 1e-12
    assert python_live["driver_static"]["P_BY_defined_as_product"] is True


def test_driver_reruns_and_regenerates_committed_outputs_byte_for_byte(python_live):
    d = python_live["driver_rerun"]
    assert d["returncode"] == 0
    assert d["ok_line"].startswith("[wave12] OK: 452 repo theorems clean; 17 Wave12 decls verified")
    assert "R_cross=1.0820 lP" in d["ok_line"] and "S4_excess=+241.42 dec" in d["ok_line"]
    assert d["results_json_byte_identical_to_committed"] is True
    assert d["decisions_tsv_byte_identical_to_committed"] is True


def test_rad_gate_cli_reproduces_452_theorems_31_files_and_6_self_tests(python_live):
    r = python_live["rad_cli"]
    assert r["returncode"] == 0
    assert (r["paper1_public"], r["paper1_files"]) == (69, 6)
    assert (r["exploratory_public"], r["exploratory_files"]) == (383, 25)
    assert (r["total_public"], r["total_files"]) == (452, 31)
    assert r["all_clean"] is True
    assert r["lean_check_passed"] is True and r["lean_check_decls"] == 17
    assert r["self_test_all_passed"] is True and r["self_test_cases"] == 6


def test_theorem_count_is_true_on_the_audited_commit_only(python_live):
    c = python_live["theorem_recount"]
    assert (c["d0e2d6f_audited"]["public_theorems"], c["d0e2d6f_audited"]["lean_files"]) == (452, 31)
    assert c["d0e2d6f_audited"]["all_theorems"] == 635
    for key in ("9bc6a7f_old_main", "35f67a9_main"):
        assert (c[key]["public_theorems"], c[key]["lean_files"], c[key]["all_theorems"]) == (435, 30, 602)
        assert c[key]["wave12_folder_present"] is False
    assert (c["2e64ac6_audit_head"]["public_theorems"], c["2e64ac6_audit_head"]["lean_files"]) == (640, 31)
    assert c["2e64ac6_audit_head"]["wave12_folder_present"] is False
    assert c["d0e2d6f_audited"]["wave12_folder_present"] is True


def test_four_negative_controls_cannot_fail(python_live):
    nc = python_live["negative_controls"]
    assert len(nc["controls"]) == 4
    assert nc["literal_True"] == 2
    assert nc["constant_arithmetic"] == 1
    assert nc["data_dependent"] == 1
    assert nc["flrw_ratio_sweep_inputs"] == 1000
    assert nc["flrw_ratio_sweep_max_abs_deviation_from_100"] < 1e-12
    assert nc["controls_that_can_fail"] == 0
    assert [c["line"] for c in nc["controls"]] == [358, 365, 375, 383]


def test_rad_gate_accepts_a_proof_of_false_and_misses_conflation_phrasings(python_live):
    g = python_live["gate6"]
    assert g["source_tampers_accepted"] == ["native_decide_unprinted",
                                            "one_line_section_axiom_unprinted_cheat",
                                            "open_in_axiom_unprinted_cheat"]
    control = g["source_tampers"]["sorry_printed_control"]
    assert control["gate_accepts"] is False and control["static_scan_clean"] is False
    assert g["conflation_phrasings_total"] == 6 and g["conflation_phrasings_caught"] == 1
    assert g["conflation_phrasings"]["canonical_order_control"]["gate_accepts"] is False
    assert g["one_character_witness_accepted_for_independent_countermodel"] is True
    assert g["regulator_tags_in_python"] == 7
    assert g["node_theorem_names_referenced"] == 15
    assert g["node_theorem_names_missing_from_lean"] == []
    assert g["public_theorems_referenced_by_no_node"] == [
        "regulator_non_equivalence_separation", "wave12_reverse_physics_postulate_reduction_ledger"]


def test_rad_self_tests_are_live_not_constant(python_live):
    st = python_live["gate6"]["self_test"]
    assert st["untouched_all_passed"] is True and st["cases"] == 6
    assert st["with_sorry_regex_disabled_all_passed"] is False
    assert st["with_sorry_regex_disabled_failing_cases"] == ["tamper_injected_sorry_rejected"]
    assert st["with_conflation_patterns_disabled_all_passed"] is False
    assert st["with_conflation_patterns_disabled_failing_cases"] == ["tamper_regulator_conflation_rejected"]


def test_wave12_suite_passes_in_full_tree_and_three_tests_only_read_stored_json(python_live):
    full, part = python_live["wave12_tests_full_tree"], python_live["wave12_tests_partial_tree"]
    assert (full["passed"], full["failed"], full["skipped"]) == (8, 0, 0)
    assert (part["passed"], part["failed"]) == (7, 1)
    static = python_live["wave12_tests_static"]
    assert static["total"] == 8
    assert (static["live"], static["mixed"], static["stored_json_only"]) == (4, 1, 3)
    assert [t["line"] for t in static["tests"] if t["kind"] == "stored_json_only"] == [89, 98, 111]
    assert static["tests"][1]["greater_equal_asserts"] == 2
    assert python_live["report_md"]["has_honest_open_limits_section"] is False
    assert python_live["report_md"]["lines"] == 66


# ----------------------------------------------------------------------------------------------
# C. Paper II v0.5.3
# ----------------------------------------------------------------------------------------------
def test_paper2_diff_and_new_vocabulary(paper2_live):
    s = paper2_live["static"]
    assert s["files_changed_in_paper2"] == P.P2_FILES or sorted(s["files_changed_in_paper2"]) == sorted(P.P2_FILES)
    assert s["numstat"][P.TEX_REL] == {"added": 48, "deleted": 7}
    assert s["numstat"]["paper2/README.md"] == {"added": 1, "deleted": 1}
    assert s["tex_lines_v053"] == 866
    assert (s["pdf_bytes_v052"], s["pdf_bytes_v053"]) == (1423427, 1440315)
    for term in ("Double Entropic", "QSTO", "FINENT", "BR-ORME", "IKKT", "subsumption", "headroom",
                 "exploratory/", "P_{\\mathrm{cov}}", "S_{\\mathrm{master}}"):
        assert s["new_terms"][term]["v052"] == 0 and s["new_terms"][term]["v053"] > 0, term
    assert s["paper2_verification_touched_by_commit"] is False


def test_paper2_claims_sit_on_the_tex_lines_cited_in_the_findings(paper2_live):
    ph = paper2_live["static"]["phrase_lines"]
    assert ph["qsto_exact_cure"] == [314] and ph["qsto_eliminating_frame_dependence"] == [314]
    assert ph["finent_cures_identically"] == [583] and ph["finent_relinquishing_rank1"] == [583]
    assert ph["deb_replace_conjecture"] == [758]
    assert ph["deb_equation_label"] == [759] and ph["deb_equation_body"] == [760]
    assert ph["deb_drives_standard_qm"] == [762] and ph["lower_moyal_positivity_bound"] == [762]
    assert ph["lean_path_in_exploratory"] == [764] and ph["count_452"] == [764]
    assert ph["regulators_remain_separated"] == [764]
    assert ph["table_p1_derived"] == [777] and ph["table_refutes_volume_law"] == [778]
    assert ph["table_equivalent_three_tags"] == [780]
    assert ph["table_gamma_1_vs_2"] == [781] and ph["table_kcl_16_vs_32"] == [782]
    assert ph["old_caveat_finite_dimensional_analogue"] == [483]
    assert ph["old_p4_distinct_from_corner"] == [683]


def test_paper2_citation_lines(paper2_live):
    c = paper2_live["static"]["citations"]
    assert c["CarcassiThrienAidala2026"]["cited_at_lines"] == [314, 583, 711, 758, 762]
    assert c["AidalaWayneState2026"]["cited_at_lines"] == [758]
    assert c["CarcassiKolumbanAidala2026"]["cited_at_lines"] == [758]
    assert [c[k]["bibitem_line"] for k in P.CITE_KEYS] == [861, 862, 863]
    assert all(c[k]["present_in_v052"] is False for k in P.CITE_KEYS)
    assert paper2_live["static"]["alphaxiv_links_in_bibliography"] == 2
    readme = paper2_live["static"]["readme"]
    assert readme["unittest_discover_wave5_line"] == 99
    assert readme["claims_37_under_both_line"] == 127
    assert readme["section_11_wording_line"] == 9
    assert readme["claims_200_of_200"] is True


def test_one_paper2_script_rerun_live_reproduces_boundary_shell_defects(paper2_live):
    p = paper2_live["projection_script_live"]
    assert p["returncode"] == 0
    assert p["leaves_compared"] == 214 and p["leaves_differing_beyond_1e-9"] == 0
    assert p["j_cut"] == [3, 4, 5, 6, 7, 8]
    assert p["boundary_shell_defect"] == [5.1429, 9.3333, 14.5455, 20.7692, 28.0, 36.2353]
    assert p["interior_max_defect"] == 0.0
    assert 1.95 < p["boundary_defect_loglog_slope"] < 2.02
    assert p["two_body_leak_j1_2_j2_3"] == {"9.0": 7.1429, "12.0": 5.1429, "13.0": 0.0, "16.0": 0.0}
    assert p["parent_interior_closure_error_below_1e-10"] is True


def test_recorded_paper2_suite_counts_against_the_claimed_200(paper2_live):
    suite = paper2_live["suite"]
    assert suite["available"] is True
    assert suite["record"] == _strict_load(P.SUITE_RECORD_JSON)
    d = suite["derived"]
    assert d["unified_ok"] == 85
    assert d["wave4_passed_in_git_checkout"] == 26 and d["wave4_passed_in_exported_tree"] == 25
    assert (d["wave5_passed_system_python"], d["wave5_skipped_system_python"]) == (88, 1)
    assert d["wave5_collected"] == 89 and d["wave5_pillar_tests"] == 37
    assert (d["wave5_curated_passed_under_uv"], d["wave5_curated_skipped_under_uv"]) == (52, 0)
    assert d["claimed_total"] == 200 and d["reproduced_total_pytest_plus_uv_route"] == 200
    assert d["unified_ok"] + d["wave4_passed_in_git_checkout"] + d["wave5_pillar_tests"] \
        + d["wave5_curated_passed_under_uv"] == 200
    assert (d["wave5_unittest_discover_ok"], d["wave5_unittest_discover_errors"],
            d["wave5_unittest_discover_failures"]) == (28, 7, 2)
    assert d["wave5_unittest_discover_same_in_git_checkout"] is True
    assert d["scripts_and_figure_generators_exit_zero"] == 9
    rec = suite["record"]
    assert rec["gpu_or_modal_launches"] == 0
    assert len(rec["exported_tree"]) == 15 and len(rec["commands"]) == 15
    assert not any("--modal" in cmd for cmd in rec["commands"].values())
    trace = rec["git_checkout"]["g00_modal_import_trace"]["trace"]
    assert trace["tests_discovered"] == 37
    assert trace["covariant_adm_oneloop_resolves_to_package_init"] is True
    assert trace["package_has_pv_5ghost_params"] is False
    assert trace["first_importer_chain"][-1] == "verification/unified_20261129/oneloop_4pt_amplitude.py:3246"


def test_pdf_builds_twice_to_63_pages_and_matches_the_committed_pdf(paper2_live):
    new, old = paper2_live["pdf_build_v053"], paper2_live["pdf_build_v052"]
    assert new["pass_returncodes"] == [0, 0]
    assert new["pages"] == 63 and old["pages"] == 61 and paper2_live["pdf_page_delta"] == 2
    assert new["undefined_references"] == 0 and new["undefined_citations"] == 0
    assert new["latex_warnings"] == 0
    assert new["overfull_hboxes"] == 7 and max(new["overfull_widths_pt"]) == 96.17
    assert new["overfull_widths_pt"] == old["overfull_widths_pt"]
    assert paper2_live["pdf_overfull_boxes_added_by_v053"] == []
    labels = new["labels"]
    assert labels["sec:adm_reduction"]["number"] == "6.2"
    assert labels["sec:wave5_corners"]["number"] == "11.2"
    assert labels["sec:wave4_bulk_corner"]["number"] == "10.2"
    assert labels["sec:reverse_physics_4dqg"] == {"number": "13.1", "page": 53}
    assert labels["eq:double_entropic_bound"] == {"number": "32", "page": 53}
    assert labels["tab:reverse_physics_lattice"] == {"number": "7", "page": 57}
    c = paper2_live["pdf_committed"]
    assert c["committed_pages"] == 63
    assert c["text_identical_to_fresh_build"] is True
    assert c["title_page_has_working_research_draft_v053"] is True
    assert c["occurrences_v0_5_3"] == 6 and c["occurrences_v0_5_2"] == 0


# ----------------------------------------------------------------------------------------------
# D. Ancestry, split blueprint and paper2-only recipe
# ----------------------------------------------------------------------------------------------
def test_ancestry_and_commit_shape(hygiene_live):
    h = hygiene_live
    assert h["audited_commit"] == P.SRC and h["parent"] == P.OLD and h["parent_is_old_main"] is True
    assert h["main_commits_ahead_of_parent"] == 4 and h["of_which_merges"] == 2
    assert h["files_touched"] == 19 and h["areas_touched"] == 4
    assert h["files_touched_by_area"] == {"root_README": 1, "exploratory_README": 1,
                                          "wave12_folder": 14, "paper2": 3}
    assert h["paper2_identical_between_parent_and_main"] is True
    assert h["readme_v6_map_lines"] == {"d0e2d6f": 0, "main": 1}
    assert h["quarantined_commit_is_ancestor_of_audited"] is False
    assert h["quarantined_commit_is_ancestor_of_main"] is False
    assert h["tracked_dot_agents_files"] == {"d0e2d6f": 0, "main": 0}
    assert h["wave12_folder_files"] == {"d0e2d6f": 14, "main": 0, "audit_head": 0}
    assert h["wave12_top_level_files_in_commit"] == 8
    assert h["mirror"]["top_level_files_present"] == 5 and h["mirror"]["top_level_files_identical"] == 5
    assert h["mirror"]["missing"] == ["build_reverse_physics_lattice.py", "make_wave12_figures.py",
                                      "test_wave12_reverse_physics_lattice.py"]


def test_three_branch_split_is_lossless_in_a_throwaway_clone(split_live):
    s = split_live["split_blueprint"]
    assert s["returncode"] == 0
    assert s["branch_files"] == [14, 3, 2] and s["union_files"] == 19
    assert s["branch1_paths_outside_wave12"] == 0 and s["branch2_paths_outside_paper2"] == 0
    assert s["branch3_files"] == ["README.md", "exploratory/README.md"]
    assert s["branch3_keeps_v6_map_line"] == 1 and s["branch3_conflict_markers"] == 0
    assert s["all_three_parents_are_main"] is True
    assert s["lossless"] is True
    assert s["merged_tree"] == s["threeway_tree_of_audited_commit_onto_main"]
    assert s["merged_tree"].startswith("c57ccbf35e73")
    assert s["working_tree_status_lines_after"] == 0
    assert split_live["pushes"] == 0


def test_recipe_holds_by_default_and_applies_cleanly_only_with_override(split_live):
    r = split_live["recipe"]
    assert r["default_run_returncode"] == 3 and r["default_run_prints_hold"] is True
    assert r["default_run_warns_about_dangling_lean_path"] is True
    assert r["branch_exists_after_default_run"] is False
    assert r["apply_returncode"] == 0
    assert r["apply_changed_files"] == sorted(P.P2_FILES)
    assert r["apply_paths_outside_paper2"] == 0
    assert r["apply_paper2_differs_from_audited_commit"] is False
    assert r["apply_paper2_subtree"] == r["audited_paper2_subtree"]
    assert r["apply_parent_is_main"] is True and r["apply_status_lines_after"] == 0
    assert r["apply_tree"].startswith("cf97793bd41e")
    assert r["bare_index_only_returncode"] == 0 and r["both_forms_give_same_tree"] is True


def test_recipe_refusals_and_shared_worktree_guard(split_live, ctx):
    r = split_live["recipe"]
    assert r["second_run_returncode"] == 2
    assert r["unknown_flag_returncode"] == 2
    assert r["linked_worktree_returncode"] == 2 and r["linked_worktree_message_ok"] is True
    assert r["bare_without_index_only_returncode"] == 2
    assert r["non_repository_returncode"] == 2
    assert r["shared_worktree_constant_found_in_recipe"] is True
    assert r["shared_worktree_guard_returncode_on_patched_copy"] == 2
    assert r["shared_worktree_guard_message_ok"] is True
    assert r["shared_worktree_guard_left_no_branch"] is True
    s = r["static"]
    assert s["has_archive_form"] is True and s["uses_path_restore_checkout"] is False
    assert s["pushes_or_fetches"] is False and s["mentions_quarantined_commit_guard"] is True
    assert s["shared_worktree_guard_precedes_first_git_command"] is True
    assert s["default_exit_is_hold"] is True
    # Every recipe target used by the probes lives under the temporary directory.
    assert not str(ctx.root).startswith(str(P.WORKTREES_ROOT))
    assert P.RECIPE_VERDICT == "HOLD"


def test_shared_worktree_git_is_limited_to_four_read_only_verbs():
    for verb in ("status", "branch", "checkout", "switch", "commit", "stash", "merge", "cherry-pick",
                 "rebase", "reset", "worktree", "push", "rev-parse", "ls-tree"):
        with pytest.raises(RuntimeError):
            P.sgit(verb)
    source = (HERE / "probes_revphys_paper2.py").read_text(encoding="utf-8")
    assert source.count('"-C", str(SHARED_WORKTREE)') == 1
    with pytest.raises(RuntimeError):
        P.cgit(P.SHARED_WORKTREE, "status")
    for banned in ("modal run", "modal deploy", "--modal", "git push", "requests.get", "urlopen"):
        assert banned not in source, banned


# ----------------------------------------------------------------------------------------------
# Deliverables
# ----------------------------------------------------------------------------------------------
def test_results_json_is_strict_and_matches_a_live_rerun(recorded, lean_live, python_live, paper2_live,
                                                         hygiene_live, split_live):
    text = P.RESULTS_JSON.read_text(encoding="utf-8")
    assert not re.search(r"\b(NaN|Infinity)\b", text)
    P.assert_clean_json(text)
    assert set(recorded) == {"meta", "lean", "python", "paper2", "hygiene", "machine_state", "split_and_recipe"}
    live = {"lean": lean_live, "python": python_live, "paper2": paper2_live, "hygiene": hygiene_live,
            "split_and_recipe": split_live}
    for key, value in live.items():
        diffs = _same(json.loads(json.dumps(value)), recorded[key], key)
        assert diffs == [], diffs[:8]
    assert recorded["meta"]["severity_counts"] == {"CRITICAL": 8, "MAJOR": 10, "MINOR": 8, "VERIFIED_PASS": 8}
    assert recorded["meta"]["paper2_only_recipe_verdict"] == "HOLD"
    assert recorded["meta"]["shared_worktree_git_verbs"] == ["show", "log", "diff", "archive"]
    assert recorded["machine_state"]["volatile"] is True


def test_findings_summary_table_has_id_and_severity_columns_and_matches_the_index(findings_text):
    lines = findings_text.splitlines()
    start = lines.index("## Summary table")
    header_idx = next(i for i in range(start, len(lines)) if lines[i].startswith("|"))
    header = [c.strip() for c in lines[header_idx].strip("|").split("|")]
    assert "ID" in header and "Severity" in header
    rows = []
    for ln in lines[header_idx + 2:]:
        if not ln.startswith("|"):
            break
        cells = [c.strip() for c in ln.strip("|").split("|")]
        rows.append((cells[header.index("ID")], cells[header.index("Severity")]))
    assert rows == P.FINDINGS
    assert len(rows) == len(set(r[0] for r in rows)) == 34
    assert all(not r[0].startswith("CIT") for r in rows)
    assert {r[1] for r in rows} == {"CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS"}
    for prefix in ("RPL-", "RPP-", "P2V-", "HYG-"):
        assert any(r[0].startswith(prefix) for r in rows)
    assert "**Severity counts (my findings only):** 8 CRITICAL, 10 MAJOR, 8 MINOR, 8 VERIFIED_PASS." in findings_text
    for fid, sev in P.FINDINGS:
        assert f"### {fid} ({sev})" in findings_text, fid


def test_findings_cover_all_17_theorems_citations_blueprint_verdict_and_limits(findings_text):
    for name, _cls, _finding in P.THEOREMS:
        assert f"`{name}`" in findings_text, name
    sections = [ln for ln in findings_text.splitlines() if ln.startswith("## ")]
    assert sections[-1] == "## Honest Open Limits"
    assert sections.index("## Rebase / split blueprint") < sections.index("## Cherry-pick recipe verdict") \
        < sections.index("## Honest Open Limits")
    cit = findings_text.split("## Lead-auditor citation cross-reference (CIT-1..CIT-5)")[1].split("\n## ")[0]
    for k in range(1, 6):
        assert f"| CIT-{k} |" in cit
    verdict = findings_text.split("## Cherry-pick recipe verdict")[1].split("\n## ")[0]
    assert "**HOLD.**" in verdict and "APPLY" in verdict
    blueprint = findings_text.split("## Rebase / split blueprint")[1].split("\n## ")[0]
    for fragment in ('archive "$SRC" -- "$W12" | tar -x -C "$C"',
                     'apply --3way --index',
                     'switch -c paper2/v0.5.3-reverse-physics-framing "$BASE"',
                     'switch -c research/wave12-reverse-physics-lattice-rebased "$BASE"',
                     'switch -c docs/wave12-root-navigation "$BASE"'):
        assert fragment in blueprint, fragment
    assert "checkout" not in blueprint.replace("git checkout <commit> -- <paths>", "")
    assert P.BASE in blueprint and P.SRC in blueprint and P.OLD in blueprint


def test_numbers_quoted_in_findings_agree_with_the_probes(findings_text, recorded):
    n = recorded["python"]["independent_numbers"]
    assert f"{n['R_cross_bit_per_planck_volume']:.10f}" in findings_text          # 1.0820212807
    assert f"{n['S4_End_excess_decades_over_k_dS']:.5f}" in findings_text         # 241.41745
    assert "1.1907413006e123" in findings_text and abs(n["k_dS"] / 1.1907413006e123 - 1) < 1e-9
    assert f"{recorded['python']['witness_4x4']['defect_tampered']:.10f}" in findings_text
    assert recorded["split_and_recipe"]["split_blueprint"]["merged_tree"][:12] in findings_text
    assert recorded["split_and_recipe"]["recipe"]["apply_tree"][:12] in findings_text
    assert "63 pages" in findings_text and recorded["paper2"]["pdf_build_v053"]["pages"] == 63
    assert "+48 / -7" in findings_text
    assert "435 / 30" in findings_text and "657 / 32" in findings_text
    copies = recorded["machine_state"]["worktree_gatekeeper_copies"]
    assert f"1 of {copies}" in findings_text


def test_decisions_tsv_header_and_no_duplicate_rows():
    lines = DECISIONS_TSV.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "timestamp\tcomponent\tdecision\trationale\tartifact\tstatus"
    rows = [ln.split("\t") for ln in lines[1:]]
    assert len(rows) >= 10
    assert all(len(r) == 6 and all(c.strip() for c in r) for r in rows)
    assert len({tuple(r) for r in rows}) == len(rows)
    assert len({(r[1], r[2]) for r in rows}) == len(rows)
    assert all(re.fullmatch(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}Z", r[0]) for r in rows)
    assert {r[5] for r in rows} <= {"CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "HOLD", "DECIDED"}
    assert any(r[5] == "HOLD" for r in rows)
    for r in rows:
        assert (HERE / r[4]).exists(), r[4]


def test_folder_contents_banned_token_and_strict_json():
    names = {p.name for p in HERE.iterdir() if p.is_file()}
    assert EXPECTED_FILES <= names, EXPECTED_FILES - names
    assert not any(p.suffix == ".lean" for p in HERE.iterdir())
    for p in sorted(HERE.iterdir()):
        if p.is_file():
            assert P.BANNED_TOKEN not in p.read_text(encoding="utf-8", errors="replace").lower(), p.name
    for name in ("probes_revphys_paper2_results.json", "paper2_suite_run_record.json"):
        _strict_load(HERE / name)


def test_no_tracked_file_in_the_shared_worktree_was_modified(tracked_changes_at_start, lean_live, python_live,
                                                             paper2_live, split_live):
    assert P.sgit("diff", "--name-only", "HEAD") == tracked_changes_at_start
