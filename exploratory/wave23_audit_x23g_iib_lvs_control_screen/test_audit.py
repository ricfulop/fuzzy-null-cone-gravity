"""Audit X23G test suite.

Run from this folder:
  OMP_NUM_THREADS=2 ... PYTHONDONTWRITEBYTECODE=1 python3 -m pytest -p no:cacheprovider -W error -v test_audit.py
Checks: hygiene contract, independent headline numbers, handoff == live recomputation with one
mutation per handoff leaf, erratum 51 grade flips of the auditor's own verdict, Lean compile and
live mutations, pi / zeta(3) enclosures used by the Lean file, KS recount / tail-screen totals.
"""
import copy
import json
import math
import os
import re
import sys
from fractions import Fraction
from pathlib import Path

import pytest

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import audit_core  # noqa: E402
import lean_check  # noqa: E402
import lean_gen  # noqa: E402
import reproduce  # noqa: E402
import verdict  # noqa: E402

TOKEN = chr(111) + chr(114) + chr(120)
ZETA3 = 1.2020569031595942
SEVERITIES = {"CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"}


# ----------------------------------------------------------------------------- fixtures
@pytest.fixture(scope="session", autouse=True)
def _clean_bytecode():
    yield
    for root, dirs, files in os.walk(HERE, topdown=False):
        for f in files:
            if f.endswith(".pyc"):
                os.remove(os.path.join(root, f))
        for d in dirs:
            if d == "__pycache__":
                p = os.path.join(root, d)
                for f in os.listdir(p):
                    os.remove(os.path.join(p, f))
                os.rmdir(p)


@pytest.fixture(scope="session")
def core():
    return audit_core.compute(include_sugra=True)


@pytest.fixture(scope="session")
def committed_core():
    return json.loads((HERE / "outputs" / "audit_core.json").read_text())


@pytest.fixture(scope="session")
def handoff():
    return json.loads((HERE / "wave24_handoff.json").read_text())


@pytest.fixture(scope="session")
def live_handoff(core):
    h = reproduce.build_handoff(core, reproduce.load("ks_recount.json"),
                                reproduce.load("fibration_screen.json"),
                                reproduce.load("audit_23g_suite.json"),
                                reproduce.load("lean_verification.json"),
                                reproduce.load("audit_23g_lean.json"))
    return json.loads(json.dumps(h, allow_nan=False))


@pytest.fixture(scope="session")
def lean_live():
    return lean_check.check()


def repo_files():
    out = []
    for root, dirs, files in os.walk(HERE):
        dirs[:] = [d for d in dirs if d != "__pycache__"]
        for f in files:
            if not f.endswith(".pyc"):
                out.append(Path(root) / f)
    return sorted(out)


# ----------------------------------------------------------------------------- hygiene
def test_banned_token_absent_from_bytes_and_names():
    for p in repo_files():
        assert TOKEN not in str(p.relative_to(HERE)).lower(), p
        assert TOKEN.encode() not in p.read_bytes().lower(), p


def _strict(obj):
    raise ValueError(f"non-finite constant {obj}")


def test_every_json_is_strict_rfc8259():
    js = [p for p in repo_files() if p.suffix == ".json"]
    assert len(js) >= 6
    for p in js:
        json.loads(p.read_text(), parse_constant=_strict)


def test_no_pdf_archives_or_service_bodies_committed():
    for p in repo_files():
        assert p.suffix.lower() not in {".pdf", ".gz", ".html", ".zip", ".tar", ".npz"}, p
        assert p.stat().st_size < 400_000, p


def test_decisions_tsv_unique_and_rectangular():
    rows = (HERE / "decisions.tsv").read_text().splitlines()
    assert rows[0].split("\t")[0] == "id"
    width = len(rows[0].split("\t"))
    assert len(rows) == len(set(rows))
    ids = [r.split("\t")[0] for r in rows[1:]]
    assert len(ids) == len(set(ids)) and len(ids) >= 12
    for r in rows:
        assert len(r.split("\t")) == width, r
    text = "\n".join(rows)
    for needle in ("alltoric.spec.gz", "5101f5a8f98b664c70424b2aaf9846c15121207bea4d57e389adf98984fd0038",
                   "cydata.cgi", "54ba6d46c072718499b59d290d5a49b850dca0e8"):
        assert needle in text


def test_findings_tsv_is_generated_from_verdict_code():
    lines = (HERE / "findings.tsv").read_text().splitlines()
    assert lines[0] == "id\tseverity\tkind\tsubject\tevidence"
    expect = ["\t".join(f) for f in verdict.FINDINGS]
    assert lines[1:] == expect
    for f in verdict.FINDINGS:
        assert f[1] in SEVERITIES


def test_report_structure():
    rep = (HERE / "report.md").read_text()
    heads = re.findall(r"^## (.+)$", rep, flags=re.M)
    assert heads[-1].strip() == "Honest Open Limits"
    for k in range(1, 8):
        m = re.search(rf"^## Task {k}\b.*?(?=^## )", rep, flags=re.M | re.S)
        assert m and "**Verdict:**" in m.group(0), k
    assert "Certified" in rep and "Numerical" in rep
    for fid, sev, *_ in verdict.FINDINGS:
        assert re.search(rf"\b{re.escape(fid)}\b[^\n]*\b{sev}\b", rep), fid


def test_paper_folders_untouched():
    root = HERE.parents[1]
    for p in repo_files():
        rel = p.relative_to(root).as_posix()
        assert rel.startswith("exploratory/wave23_audit_x23g_iib_lvs_control_screen/")


# ----------------------------------------------------------------------------- independent numbers
def thr(kappa, n):
    return 16 * n * (2 * math.pi) ** 3 / (3 * ZETA3 * math.sqrt(kappa))


def u_lead(chi_hat, kappa, n=1):
    return (9 * kappa * chi_hat ** 2 * ZETA3 ** 2 / (32 * n ** 2 * (2 * math.pi) ** 6)) ** (1 / 3)


def test_thresholds_independent(handoff):
    t = handoff["thresholds"]
    assert abs(t["pair_dP5"] - thr(4, 2)) < 1e-6 and abs(t["pair_dP5"] - 1100.559) < 1e-3
    assert abs(t["single_dP5"] - thr(4, 1)) < 1e-6 and 550 < t["single_dP5"] < 551
    assert abs(t["single_dP0"] - thr(9, 1)) < 1e-6 and 366 < t["single_dP0"] < 367
    # F2: u = chi(dP5)/24 = 1/3 at the crossing
    assert abs(u_lead(t["F2_crossing"], 4, 2) - 1 / 3) < 1e-6


def test_appendix_a_headlines(handoff, core):
    a = handoff["appendix_a"]
    assert (a["chi_hat"], a["kappa"], a["o7_cube"], a["o7_euler"], a["h21_minus"]) == (-420, 9, 0, 36, 115)
    assert abs(a["u"] - u_lead(-420, 9)) < 1e-8 and 2.1887 < a["u"] < 2.1888
    assert a["cover_budget_before_flux"] == 20
    c = core["appendix_a"]
    assert c["DZ"]["cube"] == 9 and c["DZ"]["euler"] == 3 and c["DZ"]["diagonal_defect"] == 0
    assert (c["o7_o7_Z"], c["o7_Z_Z"]) == (1, -3)  # O7 meets the P2 in a line (H^2 = 1, K.H = -3)
    assert c["chi"] == -420 and c["stretch_grade"] == "PASS"


def test_ks_11_491_headlines(handoff, core):
    k = handoff["ks_11_491"]
    assert (k["low_charge_coordinate"], k["abs_Q_cover"], k["chi_hat"], k["h21_minus"]) == ("z1", 8, -960, 251)
    assert k["any_diagonal_divisor"] is False and k["unique_2face_triangulations"] is True
    assert k["fibration_rho_base"] == [2] and k["incompatible_cones"] == [0]
    assert k["rays_into_2cone_interior"] == [0] and k["fibre_form_rank"] == 10
    c2 = k["c2_dot_coordinate_divisors"]
    assert min(c2) == -4 and sum(x for x in c2 if x < 0) == -40  # 23G's bound step 2 is the sum of negatives
    kk = core["ks_11_491"]
    assert kk["chi"] == -960 and kk["c2_matches_printed"] and kk["n_monomials"] == 680
    # unique KS entry for (11,491) is "M:680 N:26"; the rebuilt polytope has the same point counts
    assert (kk["n_points_polytope"], kk["n_points_dual_polytope"]) == (680, 26)
    ks = json.loads((HERE / "outputs" / "ks_recount.json").read_text())
    assert ks["cgi_counts"]["11,491"]["count"] == 1
    for d in kk["diagonality"]:
        if Fraction(d["cube"]) > 0:
            assert Fraction(d["max_abs_defect"]) > 0, d["divisor"]
    # 23G's printed bound is valid but loose: exact chi_hat = -960 <= -784
    assert kk["bound_23G"]["chi_hat_max"] == -784 and k["chi_hat"] <= -784


def test_flux_and_counts(handoff):
    f = handoff["flux_c1"]
    assert f["ks_refined_need_gt"] == 168 and f["ks_shortfall_factor"] == 7
    assert Fraction(f["appA_refined_need_gt"]) == Fraction(2, 3) * 116
    assert Fraction(f["appA_shortfall_factor"]) == Fraction(2, 3) * 116 / 20
    ks = handoff["ks_recount"]
    assert (ks["pairs"], ks["polytopes"], ks["pairs_abs_chi_ge_551"], ks["pairs_abs_chi_ge_1101"]) == (112, 429, 111, 0)
    t = handoff["tail_fibration_screen"]
    assert (t["polytopes"], t["no_fibration"], t["has_P2_base"], t["all_rho_ge_2"]) == (429, 0, 0, 429)


def test_sugra_check_supports_leading_formula(core):
    s = core["sugra"]
    for name, case in s.items():
        assert case["hessian_positive"] and case["V_negative"], name
        assert case["rel_dev_from_first_order"] < 1e-3, name
    assert s["appA_gs0.1_a2pi"]["u_sugra"] == s["appA_gs0.1_a2pi_A3_W02"]["u_sugra"]


def test_lemma_controls(core):
    lc = core["lemma_controls"]
    ks, appa, main = lc["ks_11_491"], lc["appendix_A"], lc["main_1206"]
    # lemma: a compatible fibration over a base with rho >= 2 forbids a diagonal divisor
    assert ks["diagonal_divisors_with_positive_cube"] == []
    assert [(f["rho_base"], f["incompatible_cones"]) for f in ks["fibrations"]] == [(2, 0)]
    # controls: rho = 1 base allows diagonal divisors; App. A's diagonal P2 lives in an incompatible phase
    assert [(f["rho_base"], f["incompatible_cones"]) for f in main["fibrations"]] == [(1, 0)]
    assert main["diagonal_divisors_with_positive_cube"] == ["z4", "z7", "z8"]
    assert all(f["incompatible_cones"] > 0 and f["rho_base"] >= 2 for f in appa["fibrations"])
    assert "Z" in appa["diagonal_divisors_with_positive_cube"]


def test_23g_table_reproduced(core):
    t = core["table_23g"]
    assert t["all_agree"] and t["pass_rows"] == ["dP8 exchange App. A"]


def test_ks_recount_and_tail_screen_consistent():
    ks = json.loads((HERE / "outputs" / "ks_recount.json").read_text())
    fib = json.loads((HERE / "outputs" / "fibration_screen.json").read_text())
    assert ks["distinct_pairs"] == 30108 and ks["selected_pairs"] == 112 == len(ks["cgi_counts"])
    assert sum(v["count"] for v in ks["cgi_counts"].values()) == ks["cgi_polytopes_total"] == 429
    assert set(fib["per_pair"]) == set(ks["cgi_counts"])
    for pair, v in fib["per_pair"].items():
        assert v["polytopes"] == ks["cgi_counts"][pair]["count"], pair
    for key in ("polytopes", "no_fibration", "has_P2_base", "all_rho_ge_2"):
        assert sum(v[key] for v in fib["per_pair"].values()) == fib["totals"][key]
    assert "11,491" in ks["cgi_counts"]


def test_23g_suite_record():
    s = json.loads((HERE / "outputs" / "audit_23g_suite.json").read_text())
    assert s["baseline_suite"] == {"returncode": 0, "summary": "55 passed"}
    assert s["handoff_leaf_fields"] == s["handoff_mutations_caught"] == 38
    assert s["handoff_mutations_escaped"] == []
    assert s["source_commit"] == "54ba6d46c072718499b59d290d5a49b850dca0e8"
    lean = json.loads((HERE / "outputs" / "audit_23g_lean.json").read_text())
    assert lean["verify_lean_returncode"] == 0 and lean["rerun_record_identical_to_committed"]
    assert lean["theorems"] == lean["auditor_probe"]["theorems_found"] == 117
    assert lean["auditor_probe"]["axioms"] == [] and lean["auditor_probe"]["warnings"] == 0
    assert lean["auditor_probe"]["no_axiom_lines"] >= 117 and lean["auditor_probe"]["sorry"] == 0
    assert lean["mutation_returncodes"] == [1, 1, 1]


def test_committed_core_equals_live(core, committed_core):
    assert json.loads(json.dumps(core, allow_nan=False)) == committed_core


# ----------------------------------------------------------------------------- handoff consistency
def leaves(obj, path=()):
    if isinstance(obj, dict):
        for k in sorted(obj):
            yield from leaves(obj[k], path + (k,))
    elif isinstance(obj, list) and obj:
        for i, v in enumerate(obj):
            yield from leaves(v, path + (i,))
    else:
        yield path, obj


def mismatches(committed, live):
    a, b = dict(leaves(committed)), dict(leaves(live))
    bad = sorted(set(a) ^ set(b), key=str)
    bad += [p for p in a if p in b and (a[p] != b[p] or type(a[p]) is not type(b[p]))]
    return bad


def mutate(value):
    if isinstance(value, bool):
        return not value
    if isinstance(value, int):
        return value + 1
    if isinstance(value, float):
        return value * (1 + 1e-7) + 1e-9
    if isinstance(value, str):
        return value + "_x"
    if value == []:
        return ["x"]
    return "mutated"


def set_path(obj, path, value):
    for p in path[:-1]:
        obj = obj[p]
    obj[path[-1]] = value


def test_handoff_equals_live_recomputation(handoff, live_handoff):
    assert mismatches(handoff, live_handoff) == []


def test_handoff_every_leaf_mutation_is_caught(handoff, live_handoff):
    paths = [p for p, _ in leaves(handoff)]
    assert len(paths) >= 90
    escaped = []
    for p, v in leaves(handoff):
        m = copy.deepcopy(handoff)
        set_path(m, p, mutate(v))
        if p not in mismatches(m, live_handoff):
            escaped.append(p)
    assert escaped == []


def test_handoff_headline_literals(handoff):
    assert handoff["family_verdict"] == "NO-REOPEN" and handoff["family_verdict_23G"] == "REOPEN-POSSIBLE"
    assert handoff["F3"] == "CONFIRMED" and handoff["F7"] == "REFUTED"
    assert handoff["appendix_a_T1_T3"] == ["PASS", "OPEN"]
    assert handoff["severity_tally"] == {"CRITICAL": 1, "MAJOR": 1, "MINOR": 4, "VERIFIED_PASS": 8, "OPEN": 4}
    assert handoff["grades_23G_findings"]["F7"] == "CRITICAL"
    assert handoff["next_step"].startswith("STOP (recommendation)")
    assert handoff["remote_usd"] == 0 and handoff["pushed"] is False and handoff["pull_request"] is False
    assert handoff["core_link"] == 3 and handoff["criterion"] == "C1"


# ----------------------------------------------------------------------------- erratum 51
def test_verdict_is_computed_not_literal(core, handoff):
    v = verdict.compute(core)
    assert v["family_verdict"] == handoff["family_verdict"]
    assert v["severity_tally"] == handoff["severity_tally"]
    assert sum(v["severity_tally"].values()) == len(verdict.FINDINGS)


def test_grade_flip_appendix_a_t3_changes_family_verdict(core):
    assert verdict.compute(core)["family_verdict"] == "NO-REOPEN"
    assert verdict.flipped(core, "appA_T3_PASS") == "REOPEN-CANDIDATE"


def test_grade_flip_database_changes_family_verdict(core):
    assert verdict.flipped(core, "diagonal_OPEN_chiral_OPEN") == "REOPEN-POSSIBLE"
    # two independent strikes: lifting only the diagonality strike keeps NO-REOPEN
    assert verdict.flipped(core, "diagonal_OPEN_only") == "NO-REOPEN"


def test_grade_flip_f7(core):
    db = verdict.database_grades(core)
    assert verdict.f7_status(db) == "REFUTED"
    for grade, want in (("OPEN", "UNDETERMINED"), ("PASS", "CONFIRMED")):
        d = copy.deepcopy(db)
        d["ks_11_491_low_charge"]["diagonal_dP"] = grade
        assert verdict.f7_status(d) == want


def test_core_input_mutations_flip_grades(core):
    c = copy.deepcopy(core)
    c["ks_11_491"]["any_diagonal_divisor"] = True
    c["ks_11_491"]["D1_D2_same_class"] = False
    assert verdict.compute(c)["family_verdict"] == "REOPEN-POSSIBLE"
    c = copy.deepcopy(core)
    c["appendix_a"]["o7_cube"] = 1
    assert verdict.f3_status(c) == "REFUTED"
    c = copy.deepcopy(core)
    c["ks_11_491"]["low_charge"]["chi_hat"] = -500
    assert verdict.database_grades(c)["ks_11_491_low_charge"]["chi_hat_window"] == "FAIL"


def test_severity_flip_changes_tally():
    f = [list(x) for x in verdict.FINDINGS]
    f[0][1] = "MAJOR"
    t = verdict.tally([tuple(x) for x in f])
    assert t != verdict.tally() and t["MAJOR"] == 2


def test_key_input_mutation_breaks_headline():
    # mutation test: a different O7 cube changes chi_hat and the stretch, so the headline check fails
    assert abs(audit_core.u_common(-420 + 2 * 3, [9]) - u_lead(-420, 9)) > 1e-3
    assert abs(thr(4, 2) - thr(5, 2)) > 50


# ----------------------------------------------------------------------------- Lean
def test_lean_file_is_generated_text():
    assert (HERE / "X23GAudit.lean").read_text() == lean_gen.render()


def test_lean_compiles_clean_with_live_mutations(lean_live):
    r = lean_live
    assert r["returncode"] == 0 and r["errors"] == 0 and r["warnings"] == 0
    assert r["sorry"] == 0 and r["native_decide"] == 0
    assert set(r["axioms"]) <= {"propext", "Classical.choice", "Quot.sound"}
    assert r["theorems"] == r["theorems_without_axioms"] == 48
    assert r["mutations_live"] == len(lean_check.MUTATIONS) >= 3
    assert "4.36.0" in r["lean_version"]


def test_lean_record_matches_live(lean_live):
    rec = json.loads((HERE / "outputs" / "lean_verification.json").read_text())
    assert rec == json.loads(json.dumps(lean_live))


def _atan_bounds(x, terms):
    s, lo_hi = Fraction(0), []
    for k in range(terms):
        s += Fraction((-1) ** k, 2 * k + 1) * x ** (2 * k + 1)
        lo_hi.append(s)
    return min(lo_hi[-2:]), max(lo_hi[-2:])


def test_pi_enclosure_by_machin_series():
    lo5, hi5 = _atan_bounds(Fraction(1, 5), 14)
    lo239, hi239 = _atan_bounds(Fraction(1, 239), 6)
    lo, hi = 16 * lo5 - 4 * hi239, 16 * hi5 - 4 * lo239
    assert Fraction(314159265, 10 ** 8) <= lo and hi <= Fraction(314159266, 10 ** 8)


def test_zeta3_enclosure_by_alternating_series():
    # zeta(3) = (5/2) sum_{n>=1} (-1)^(n+1) / (n^3 C(2n, n)); terms decrease, so partial sums bracket
    s, parts = Fraction(0), []
    for n in range(1, 25):
        s += Fraction((-1) ** (n + 1), n ** 3 * math.comb(2 * n, n))
        parts.append(Fraction(5, 2) * s)
    lo, hi = min(parts[-2:]), max(parts[-2:])
    assert Fraction(120205690, 10 ** 8) <= lo and hi <= Fraction(120205691, 10 ** 8)
