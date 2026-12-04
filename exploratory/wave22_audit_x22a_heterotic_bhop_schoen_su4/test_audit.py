"""Audit X22A tests: hygiene contract, headline numbers, live input mutations, and binding of every
handoff leaf (rebuild comparison plus two mutations per leaf)."""
import json
import re
import subprocess
import sys
from collections import Counter
from copy import deepcopy
from fractions import Fraction
from pathlib import Path

import pytest

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

import bundle_audit  # noqa: E402
import proton_audit  # noqa: E402
import reproduce  # noqa: E402
import wilson_audit  # noqa: E402

BANNED = "".join(map(chr, (111, 114, 120)))
FOLDER = "exploratory/wave22_audit_x22a_heterotic_bhop_schoen_su4"
BRANCH = "research/wave22-audit-x22a-heterotic-bhop-schoen-su4-2026-12-03"
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
LABELS = ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")


def read_text(name):
    with open(ROOT / name, encoding="utf-8") as fh:
        return fh.read()


def git(*args):
    return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True, check=False)


@pytest.fixture(scope="session")
def computed():
    return reproduce.build()


@pytest.fixture(scope="session")
def raw():
    def reject(value):
        raise ValueError(f"non-RFC-8259 constant {value}")
    with open(ROOT / "wave23_handoff.json", encoding="utf-8") as fh:
        return json.load(fh, parse_constant=reject)


def leaf_paths(obj, prefix=()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from leaf_paths(v, prefix + (k,))
    elif isinstance(obj, list) and obj:
        for i, v in enumerate(obj):
            yield from leaf_paths(v, prefix + (i,))
    else:
        yield prefix


def perturb(value):
    if isinstance(value, bool):
        return not value
    if isinstance(value, int):
        return value + 1
    if isinstance(value, float):
        return value * 1.5 + 1.0
    if isinstance(value, str):
        return value + "_altered"
    if value is None:
        return 0
    return {"altered": True}


# ---------------------------------------------------------------- binding of the handoff
def test_handoff_matches_rebuild(raw, computed):
    reproduce.verify_handoff(raw, computed)


def test_every_handoff_leaf_is_bound(raw, computed):
    paths = list(leaf_paths(raw))
    assert len(paths) > 500
    for path in paths:
        for mutate in (lambda v: {"altered": True}, perturb):
            mut = deepcopy(raw)
            cursor = mut
            for key in path[:-1]:
                cursor = cursor[key]
            cursor[path[-1]] = mutate(cursor[path[-1]])
            with pytest.raises(AssertionError):
                reproduce.verify_handoff(mut, computed)
    with pytest.raises(AssertionError):
        reproduce.verify_handoff({**raw, "unexpected": 0}, computed)
    trimmed = deepcopy(raw)
    trimmed.pop("recommendation")
    with pytest.raises(AssertionError):
        reproduce.verify_handoff(trimmed, computed)


# ---------------------------------------------------------------- headline numbers
def test_verdict_headlines(raw):
    assert raw["recommendation"] == "HOLD"
    assert raw["S07"]["verdict"] == "CONFIRMED" and raw["S07"]["audit_severity"] == "MINOR"
    assert raw["S07"]["intended_lift"] == "vector_retained"
    assert raw["C2_consistent_lift"]["verdict"] == "CONDITIONAL"
    assert len(raw["C2_consistent_lift"]["conditions"]) == 4
    assert raw["tier_A_STOP"]["verdict"] == "CONFIRMED_ALL_BL_BREAKING_VACUA"
    assert raw["physical_proton"]["classification"] == "OPEN, plausibly unsafe"
    assert raw["yukawa"]["followup_run_as_proposed"] is False
    assert raw["severity_tally"] == {"CRITICAL": 1, "MAJOR": 4, "MINOR": 3, "VERIFIED_PASS": 10, "OPEN": 7}
    assert raw["remote_spend_usd"] == 0
    assert raw["gate_integrity"]["erratum33_reachability"] == "SATISFIED"


def test_geometry_headlines(raw):
    g = raw["geometry"]
    assert g["eq107"] == {"printed_r3_sqrt3i_over_96_section": True, "design_md_xi_2t_plus_1_24_section": False,
                          "design_md_r3_96sqrt3i_section": False, "D06_linear_form_b3_minus4_3_section": True}
    assert g["eq111"]["literal_eq111_preserves_B"] is False
    assert g["eq111"]["omega_squared_base_factor_preserves_B"] is True
    assert g["eq110_t_cubed_critical_values"] == ["-432", "-48"] and g["eq110_match"] is True
    assert Fraction(g["a_sixth"]) == Fraction(-3, 3888**2)
    assert g["base_points"]["squarefree_degree"] == 9
    assert g["free_D08"] is True and g["free_alt"] is True
    assert set(map(tuple, g["fixed_points_per_element"].values())) == {(3, 3)}
    assert g["hodge_cover"] == [19, 19] and g["hodge_quotient"] == [3, 3]


def test_wilson_headlines(raw):
    w = raw["wilson"]
    assert w["printed_pair_joint_realizations"] == 0 and w["QQT_printed_character_sum"] == [1, 0]
    assert w["violated_invariant_components"] == ["QLTbar", "QQT", "dNT", "udTbar", "ueT"]
    assert (w["n_lines"], w["n_sm_gauge_lines"], w["n_mssm_lines"], w["n_mssm_weyl_classes"]) == (81, 48, 16, 8)
    assert w["n_mssm_matter_lines_with_larger_gauge_group"] == 4 and w["n_convention_hits"] == 5
    assert w["vector_retained_is_mssm_line"] and w["canonical_is_mssm_line"]
    assert w["automorphism_maps_vector_retained_to_canonical"] is True
    for key, differing in (("printed_pair_0512177", ["Q", "d", "u"]), ("printed_pair_0505041", ["N", "Q", "e", "u"])):
        pair = w[key]
        assert pair["spinor_realizable"] and pair["vector_realizable"] and pair["joint_realizations"] == 0
        assert pair["n_convention_hits"] == 5 and pair["chi1_inverted_spinor_joint_realizations"] == 1
        assert pair["fields_differing_from_vector_derived_spinor"] == differing
        assert pair["differing_fields_all_chi1_inverted"] is True
    assert len(w["printed_pair_0505041"]["violated_invariant_components"]) == 9
    assert w["printed_pair_0512177"]["violated_invariant_components"] == w["violated_invariant_components"]
    assert w["same_relabelling_relates_0505041_to_0512177"] is False
    line = raw["wilson_lines"]["from_printed_10"]
    assert line["spinor"] == {"Q": [2, 2], "u": [1, 2], "d": [1, 0], "L": [0, 0], "e": [0, 2], "N": [0, 1]}
    assert line["spectrum"]["vector"] == {"Hu": 1, "Hd": 1, "T": 0, "Tbar": 0}
    assert raw["wilson_lines"]["from_printed_16"]["spectrum"]["vector"]["T"] == 1
    assert raw["wilson_lines"]["canonical"]["same_projected_spectrum_as_vector_retained"] is True


def test_bundle_headlines(raw):
    b = raw["bundle"]
    assert b["chern"]["index_cover"] == "-27" and b["chern"]["c3_cover"] == "-54"
    assert b["chern"]["remainder_pairing_111"] == -3 and b["chern"]["c2_V_dot_omega36"] == 387
    assert b["chern"]["determinant_characters"] == {"W1": [0, 0], "W2": [0, 0]}
    assert b["slopes"]["slopes_at_eq36"] == [-621, -378, -702, -1512, -1269, -594, -918, -27, -675]
    assert b["slopes"]["printed_eq34_is_a_slope"] is False
    assert b["slopes"]["triple_numbers_reproduce_eq35_expanded"] is True
    assert (b["leray"]["h1_V"], b["leray"]["h1_V_dual"], b["leray"]["h1_wedge2"]) == (27, 0, 4)
    assert b["leray"]["wedge_module"] == [0, 1, 1, 0, 0, 1, 0, 1, 0]
    assert b["s17"]["ext_published"] == {"Ext1_V2_V1": 4, "Ext2_V2_V1": 8}
    assert b["s17"]["ext_corrected"] == {"Ext1_V2_V1": 2, "Ext2_V2_V1": 6}
    assert (b["s17"]["moduli_bound_published_data"], b["s17"]["moduli_bound_corrected"]) == (13, 9)
    assert b["s17"]["c2_W1_twist_2h_minus_f"] == -5 and b["s17"]["min_sections_for_nonneg_c2"] == 5


def test_hidden_and_fi(raw):
    h = raw["bundle"]["hidden"]
    assert h["W_quotient"] == ["16", "10", "0"] and h["W_eq56a"] == h["W_quotient"]
    assert (h["chi_L"], h["chi_L2"]) == ("8", "58")
    fi = raw["bundle"]["fi_witness"]
    assert fi["a3"] == "163853/825000" and fi["residual"] == "0" and fi["feasible"] is True
    assert fi["visible_margin"] == "14838741/1953125" and fi["hidden_margin"] == "503651/21484375"
    lo, hi = raw["bundle"]["lambda_scan"]["threshold_bracket"]
    assert 0.4954 < lo <= hi < 0.4960
    assert raw["bundle"]["lambda_scan"]["samples"]["0.495"][0] < 0 < raw["bundle"]["lambda_scan"]["samples"]["0.496"][0]


def test_tier_a_headlines(raw):
    t = raw["tier_A_STOP"]
    assert t["neutral_state_x_values"] == [-3, 3] and t["any_even_nonzero_x"] is False
    assert t["vacua"] == {"higgs_only": True, "higgs_plus_N": False, "higgs_plus_nuL": False,
                          "higgs_plus_N_plus_nuL": False, "N_only_intermediate": False,
                          "nuL_only_no_higgs": True, "hypothetical_x6_field_plus_higgs": True}
    ops = raw["charges"]["operators"]
    assert all(ops[o] == [0, -3] for o in ("LQd", "LLe", "udd", "LHu"))
    assert all(ops[o] == [0, 0] for o in ("Nudd", "QQQL", "uude"))
    assert set(raw["charges"]["anomalies"].values()) == {0}


def test_proton_headlines(raw):
    p = raw["physical_proton"]
    assert 400 < p["central_ratio"] < 500 and 3 < p["central_ratio_at_planck_mass"] < 5
    assert abs(p["rescaled_bounds_at_100GeV"]["Knu_at_100GeV"] / 1.01e-27 - 1) < 0.01
    assert p["natural_grid_fraction_safe_not_a_probability"] < 0.5
    assert p["safety_thresholds_at_central"]["c_pp_max"] < 0.01
    assert p["dimension5_QQQL_uude_suppressed_beyond_massless_triplets"] is False
    assert set(p["assumptions"]) == {f"A{i}" for i in range(1, 9)}


def test_yukawa_headlines(raw):
    y = raw["yukawa"]
    assert y["generic_rank_with_filtration"] == 2 and y["rank3_possible"] is False
    assert y["forced_zero_block"] == [[False, False, False], [False, True, True], [False, True, True]]


def test_replay_and_lean_headlines(raw):
    r = raw["replay_22A"]
    assert r["provenance"]["gate_files_changed_after_gate"] == []
    assert not any(r["provenance"]["quarantine_ancestor_of_track"].values())
    assert r["replay"]["pytest"] == {"passed": 11, "failed": 0, "skipped": 0, "warnings": 0}
    assert r["replay"]["lean"] == {"theorems": 9, "warnings": 0, "sorry": 0, "axioms": [], "mutations_failing": 3}
    assert r["replay"]["handoff_leaves"] == 499 and r["replay"]["leaf_test_mutates_every_leaf"] is True
    lean = raw["lean"]
    assert lean["theorems"] == 37 and lean["warnings"] == 0 and lean["sorry"] == 0
    assert set(lean["axioms"]) <= {"propext", "Classical.choice", "Quot.sound"}
    assert lean["live_mutations"] == len(lean["mutations"]) >= 3


# ---------------------------------------------------------------- live input mutations
def test_input_mutations_change_headlines(monkeypatch):
    monkeypatch.setattr(bundle_audit, "LENGTH_W2", 5)
    assert bundle_audit.chern_data()["index_cover"] != -27
    monkeypatch.undo()
    assert bundle_audit.ext_groups(bundle_audit.PUSH_W1_2H_PUBLISHED) == (4, 8)
    assert bundle_audit.ext_groups(bundle_audit.PUSH_W1_2H_CORRECTED) == (2, 6)
    consistent = {"Q": (2, 2), "u": (1, 2), "d": (1, 0), "L": (0, 0), "e": (0, 2), "N": (0, 1)}
    assert len(wilson_audit.realizing(consistent, wilson_audit.PRINTED_10)) == 1
    assert len(wilson_audit.realizing(wilson_audit.PRINTED_16, wilson_audit.PRINTED_10)) == 0
    monkeypatch.setitem(proton_audit.VEV_COMPONENTS, "N", (0, 0, 6))
    assert proton_audit.remnant_analysis()["higgs_plus_N"]["dim4_rpv_forbidden_by_remnant"] is True
    monkeypatch.undo()
    W = bundle_audit.hidden_sector()["W_quotient"]
    assert bundle_audit.constraints(Fraction(109, 100), Fraction(28, 25), Fraction(61, 125), W)[2] < 0
    monkeypatch.setitem(proton_audit.FROZEN_TAU, "Knu", 6.7e32)
    assert abs(proton_audit.rescaled_bounds()["Knu_at_100GeV"] - 3e-27) < 1e-33


# ---------------------------------------------------------------- hygiene contract
def deliverable_files():
    return sorted(p for p in ROOT.rglob("*") if p.is_file() and "__pycache__" not in p.parts
                  and p.suffix != ".pyc")


def test_banned_token_and_control_bytes():
    assert BANNED not in FOLDER.casefold() and BANNED not in BRANCH.casefold()
    for path in deliverable_files():
        rel = f"{FOLDER}/{path.relative_to(ROOT).as_posix()}"
        assert BANNED not in rel.casefold(), rel
        data = path.read_bytes()
        assert BANNED not in data.decode("utf-8").casefold(), rel
        bad = set(data) & (set(range(32)) - {9, 10} | {127})
        assert not bad, (rel, bad)


def test_file_types_and_no_figures():
    allowed = {".py", ".lean", ".md", ".tsv", ".json", ".sh"}
    assert {p.suffix for p in deliverable_files()} <= allowed


def test_json_is_strict_and_canonical(raw):
    text = read_text("wave23_handoff.json")
    assert text == reproduce.dumps(raw)
    assert not re.search(r"\b(NaN|Infinity)\b", text)
    json.dumps(raw, allow_nan=False)


def test_decisions_tsv():
    lines = read_text("decisions.tsv").splitlines()
    assert lines[0] == "id\tstage\tchoice"
    rows = lines[1:]
    assert len(rows) >= 10 and len(set(rows)) == len(rows)
    ids = [r.split("\t")[0] for r in rows]
    assert len(set(ids)) == len(ids) and all(len(r.split("\t")) == 3 for r in rows)


def test_findings_tsv_matches_handoff(raw):
    rows = [r.split("\t") for r in read_text("findings.tsv").splitlines()[1:]]
    table = {r[0]: r for r in rows}
    assert len(rows) == len(table) == 25
    for k, v in raw["severity_22A_findings"].items():
        assert table[k][2:4] == [v["22A"], v["audit"]]
    for k, v in raw["audit_findings"].items():
        assert table[k][3] == v["severity"]
    assert Counter(r[3] for r in rows) == Counter({k: v for k, v in raw["severity_tally"].items() if v})


def test_report_structure(raw):
    report = read_text("report.md")
    found = re.findall(r"\*\*\[(CRITICAL|MAJOR|MINOR|VERIFIED_PASS|OPEN)\] ([SA]\d\d)", report)
    labels = {fid: lab for lab, fid in found}
    assert len(found) == len(labels) == 25
    for k, v in raw["severity_22A_findings"].items():
        assert labels[k] == v["audit"], k
    for k, v in raw["audit_findings"].items():
        assert labels[k] == v["severity"], k
    assert Counter(labels.values()) == Counter({k: v for k, v in raw["severity_tally"].items() if v})
    for probe in range(1, 8):
        assert f"## Probe {probe} |" in report
    assert "## Certified versus numerical" in report and "**Recommendation: HOLD.**" in report
    assert "| Core Link |" in report
    assert report.rstrip().rsplit("\n## ", 1)[-1].startswith("Honest Open Limits\n")


def test_sources_tsv():
    rows = [r.split("\t") for r in read_text("sources.tsv").splitlines()[1:]]
    assert len(rows) == 11
    for r in rows:
        assert r[1].startswith("https://arxiv.org/pdf/") and re.fullmatch(r"[0-9a-f]{64}", r[2])


def test_environment_and_lean_source():
    script = read_text("run_local.sh")
    for var in ("OMP_NUM_THREADS=2", "OPENBLAS_NUM_THREADS=2", "MKL_NUM_THREADS=2", "TORCH_NUM_THREADS=4",
                "ELAN_OFFLINE=1", "PYTHONDONTWRITEBYTECODE=1"):
        assert var in script
    code = re.sub(r"--[^\n]*", "", re.sub(r"/-.*?-/", "", read_text("AuditCertificates.lean"), flags=re.S))
    assert not re.search(r"\b(sorry|native_decide|admit)\b", code)
    assert not re.search(r"^\s*import\b", code, flags=re.M)


def test_git_scope_and_ancestry():
    assert git("branch", "--show-current").stdout.strip() == BRANCH
    assert git("merge-base", "--is-ancestor", BASE, "HEAD").returncode == 0
    for q in ("c3c4dca", "a0a5f68", "417c8be"):
        assert git("merge-base", "--is-ancestor", q, "HEAD").returncode == 1
    top = git("rev-parse", "--show-toplevel").stdout.strip()
    changed = subprocess.run(["git", "status", "--porcelain", "--untracked-files=all"], cwd=top,
                             capture_output=True, text=True, check=True).stdout.splitlines()
    committed = subprocess.run(["git", "diff", "--name-only", BASE, "HEAD"], cwd=top,
                               capture_output=True, text=True, check=True).stdout.splitlines()
    for path in [line[3:] for line in changed] + committed:
        assert path.startswith(FOLDER + "/") or path == FOLDER + "/", path
