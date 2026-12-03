"""Checks for the Wave 15 Track 15A Gate 4 sub-audit.

Run: python3 -m pytest -p no:cacheprovider -W error test_wave15_track15a_gate4.py
"""
import csv
import json
import re
import shutil
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
BANNED = chr(111) + chr(114) + chr(120)
AUDITED_MODULES = ("spectrum", "gravity", "hidden_moduli", "running", "flavor", "calculate", "plot_results")


@pytest.fixture(scope="session", autouse=True)
def _remove_bytecode():
    yield
    for p in list(HERE.rglob("__pycache__")):
        shutil.rmtree(p, ignore_errors=True)
    for p in HERE.rglob("*.pyc"):
        p.unlink(missing_ok=True)


def strict_load(name):
    def bad(token):
        raise ValueError(f"non-strict JSON constant {token} in {name}")
    return json.loads((HERE / name).read_text(), parse_constant=bad)


# ---------------------------------------------------------------- probe 1: twist sign and Higgs count

def test_twist_sign_and_higgs_count():
    coh = strict_load("cohomology_results.json")
    b = coh["branch_34"]
    assert coh["cech_kernels"]["3,4"]["kernel_characters"] == [10, 11]
    assert b["kernel_matches_paper"] and b["target_matches_paper_H1K2"]
    assert b["wedge2_dual_paper_rule"] == [0, 1]
    assert (b["k4_paper_rule_higgs_doublets"], b["k4_paper_rule_triplets"]) == (1, 0)
    assert b["wedge2_dual_consistent_rule"] == [8, 9]
    assert (b["k4_consistent_rule_higgs_doublets"], b["k4_consistent_rule_triplets"]) == (0, 1)
    assert coh["table3_paper_rule_matches_paper"] is True
    assert coh["table3_dual_consistent_rule"] == {}
    t = coh["twist_sign_tests"]
    assert t["minus_twist_reproduces_serre"] is True and t["plus_twist_reproduces_serre"] is False
    d = t["determinant_from_sequences"]
    assert d["sign_character"] == 6 and d["sum_of_euler_characters_mod_12"] == 6
    assert d["all_branches_det_Vu_equals_n1_plus_n2"] and d["all_branches_plus_twist_gives_SU5"]


def test_twist_arithmetic_recomputed_here():
    n1, n2, k = 3, 4, 4
    nt = 7 * (n1 + n2) % 12
    assert (n1 + n2 + 5 * nt) % 12 == 0
    minus = sorted((c - 2 * nt) % 12 for c in (10, 11))
    plus = sorted((c + 2 * nt) % 12 for c in (10, 11))
    assert minus == [8, 9] and plus == [0, 1]
    count = lambda w, cs: sum((w + c) % 12 == 0 for c in cs)
    assert (count(3 * k, plus), count(10 * k, plus)) == (1, 0)
    assert (count(3 * k, minus), count(10 * k, minus)) == (0, 1)


def test_geometry_and_e8():
    coh = strict_load("cohomology_results.json")
    g = coh["geometry"]
    assert g["smith_g_minus_I"] == [1, 1, 1, 1, 1, 1, 1, 0]
    assert g["H11_match"] and g["paper_Q_is_Z_basis_of_relations"]
    assert coh["audited_comparison"]["action_equal_up_to_transpose"] is True
    assert coh["tens"]["table2_matches_paper"] is True
    e = coh["e8"]
    assert (e["roots"], e["surviving_roots_shift_00000001"], e["projected_roots"]) == (240, 112, 128)
    assert (e["d8_helicities"], e["e8_helicities"]) == (480, 992)
    assert (e["kac_label_classes"], e["classes_with_u1"], e["faithful_order_12"],
            e["nontrivial_semisimple_classes"]) == (270, 262, 236, 7)
    assert abs(e["lambda_over_M_D8_alpha_1_25"] - 0.0237543) < 1e-7


def test_rge_live_recompute():
    import probe_rge
    r = probe_rge.predict(probe_rge.BASE, 40)
    assert abs(r["alpha_s_MZ"] - 0.120748) < 1e-6
    assert abs(r["crossing_GeV"] / 1.5613e16 - 1) < 1e-4
    assert abs(r["a3_minus_a1_at_crossing"] - 0.19457) < 1e-5
    sm_b, ms_b = probe_rge.check_one_loop_b()
    assert [str(x) for x in sm_b] == ["41/10", "-19/6", "-7"] and [str(x) for x in ms_b] == ["33/5", "1", "-3"]
    saved = strict_load("rge_results.json")
    assert abs(saved["recomputed"]["alpha_s_MZ"] - r["alpha_s_MZ"]) < 1e-9


def test_noscale_flags():
    n = strict_load("noscale_results.json")
    for key in ("metric_block_diagonal", "t_block_equals_3WWb", "V_times_(T+Tb)^3_T_independent",
                "F_matches_sum_of_squares", "dV_dt_equals_minus3V_over_t", "stationary_forces_F_zero",
                "T_axion_absent", "dilaton_matches_gate4_form", "log_derivative_matches_gate4",
                "log_derivative_negative_for_s_a_positive"):
        assert n[key] is True, key
    assert n["second_derivative_at_F0"] == "0"


def test_string_scale():
    s = strict_load("string_scale_results.json")
    assert s["standard_reproduces_kaplunovsky"] is True and s["gate4_reproduces_kaplunovsky"] is False
    assert abs(s["gate4_8pi"]["M_s_GeV"] / 1.73e18 - 1) < 5e-3
    assert abs(s["standard_32pi"]["M_s_GeV"] / s["gate4_8pi"]["M_s_GeV"] - 0.5) < 1e-12
    assert abs(s["standard_32pi"]["v_upper_if_g_s_below_one"] - 25) < 1e-9


# ---------------------------------------------------------------- probe 2

def test_sdp_verdict_and_controls():
    d = strict_load("sdp_results.json")
    assert d["verdict"]["call"].startswith("UNDECIDED")
    assert d["verdict"]["positive_control_certified_outside_all_grids"] is True
    assert d["verdict"]["max_phase1_relative_distance_tree"] < 1e-7
    assert d["verdict"]["max_margin_tau_tree"] < 0
    assert d["gate4_rhs_omits_v_dil"] is True
    for tag, g in d["grids"].items():
        c = g["variants"]["g0_50"]["farkas_exact"]
        assert c["certified_outside"] and c["scalar_all_nonnegative"] and c["blocks_all_psd"] and c["b_dot_y"] < -40, tag
        assert 0.03 < g["v_dil_norm_over_b_norm"] < 0.1, tag
        for v in ("het_gate4", "het_with_dilaton", "typeII"):
            row = g["variants"][v]
            assert row["farkas_bhat_dot_y"] > 0 and "farkas_exact" not in row, (tag, v)
            assert row["closed_cone_exact"]["certified_in_closed_cone"] is False, (tag, v)
            assert row["closed_cone_exact"]["exact_equalities"] is True, (tag, v)
        for v in ("het_gate4", "het_with_dilaton"):
            scan = g["variants"][v]["farkas_eta_scan"]
            assert scan["1e-07"] > scan["1e-08"] > scan["1e-10"] > -1e-9, (tag, v, scan)
            assert abs(scan["0"]) < 1e-9, (tag, v, scan)


def test_builder_hash_pinned():
    import hashlib
    import sdp_build_cache
    src = (sdp_build_cache.ATTACK / "exact_sum_rules_4d.py").read_bytes()
    assert hashlib.sha256(src).hexdigest() == sdp_build_cache.EXPECTED_SHA


# ---------------------------------------------------------------- probe 3

def test_lean_results():
    d = strict_load("lean_results.json")
    o = d["original"]
    assert o["returncode"] == 0 and o["warnings"] == 0 and o["errors"] == 0
    assert o["all_axioms_clean"] and o["axiom_reports"] == 9
    assert not d["gate4_has_sorry"] and not d["gate4_has_native_decide"] and d["gate4_imports"] == ["Init"]
    assert d["mutations_killed"] == d["mutations_total"] == 10
    assert all(m["killed"] for m in d["mutations"])
    assert d["instantiation"]["returncode"] == 0
    own = d["own_file"]
    assert own["returncode"] == 0 and own["warnings"] == 0 and own["no_axioms"] and not own["sorry"]


def test_own_lean_file_static():
    src = (HERE / "Gate4AuditTwist.lean").read_text()
    assert re.findall(r"^import (\S+)", src, flags=re.M) == ["Init"]
    assert not re.search(r"\bsorry\b|native_decide|\baxiom\b", src)
    assert "set_option warningAsError true" in src


# ---------------------------------------------------------------- ledger and hygiene

def test_ledger():
    d = strict_load("audit_results.json")
    allowed = {"CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"}
    ids = [f["id"] for f in d["findings"]]
    assert len(ids) == len(set(ids))
    for f in d["findings"]:
        assert set(f) == {"id", "probe", "severity", "claim", "audited_value", "recomputed_value", "evidence_file", "notes"}
        assert f["severity"] in allowed
        for ev in re.split(r";\s*", f["evidence_file"]):
            assert (HERE / ev.split(" ")[0]).exists(), ev
    sev = {f["id"]: f["severity"] for f in d["findings"]}
    assert sev["A15-01"] == "CRITICAL" and sev["A15-12"] == "OPEN"
    assert d["twist_sign"]["agree_with"] == "-2 ntilde" and d["twist_sign"]["track15c_read_after_own_computation"]
    assert d["severity_counts"] == {"CRITICAL": 1, "MAJOR": 1, "MINOR": 4, "VERIFIED_PASS": 8, "OPEN": 1}


def test_all_json_strict():
    files = sorted(HERE.glob("*.json"))
    assert len(files) >= 7
    for p in files:
        strict_load(p.name)


def test_decisions_tsv():
    rows = list(csv.reader((HERE / "decisions.tsv").read_text().splitlines(), delimiter="\t"))
    assert rows[0] == ["id", "decision", "reason", "evidence"]
    body = rows[1:]
    assert all(len(r) == 4 for r in body)
    assert len({tuple(r) for r in body}) == len(body)
    assert len({r[0] for r in body}) == len(body)


def test_banned_token_absent_everywhere():
    for p in HERE.rglob("*"):
        if p.is_file() and "__pycache__" not in p.parts:
            assert BANNED.encode() not in p.read_bytes().lower(), p.name
    assert BANNED not in HERE.name.lower()


def test_figure_fonts_arial_only_and_small():
    pdf = (HERE / "figures" / "gate4_subaudit.pdf").read_bytes()
    fonts = {f.split(b"+")[-1].decode() for f in re.findall(rb"/BaseFont\s*/([A-Za-z0-9+\-]+)", pdf)}
    assert fonts and fonts <= {"ArialMT", "Arial-BoldMT"}, fonts
    for ext in ("pdf", "png"):
        assert (HERE / "figures" / f"gate4_subaudit.{ext}").stat().st_size < 300_000
    script = (HERE / "make_figures.py").read_text()
    assert "$" not in script and '"font.family": "Arial"' in script and "FuncFormatter(plain_log)" in script


def test_markdown_links_are_file_urls():
    text = (HERE / "report.md").read_text()
    links = re.findall(r"\]\(([^)]+)\)", text)
    assert links and all(l.startswith("file://") for l in links)


def test_no_imports_from_audited_folder():
    pat = re.compile(r"^\s*(from|import)\s+(" + "|".join(AUDITED_MODULES) + r")\b", re.M)
    for p in HERE.glob("*.py"):
        src = p.read_text()
        assert not pat.search(src), p.name
        for line in src.splitlines():
            if re.match(r"\s*sys\.path\.(insert|append)\(", line):
                assert "wave14" not in line and p.name == "sdp_build_cache.py", (p.name, line)
