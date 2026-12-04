"""Audit X18A test suite: headline numbers, live recomputation, cross-checks against
18A, handoff consistency, mutation tests, Lean replay and deliverable hygiene.

    PYTHONDONTWRITEBYTECODE=1 python3 -m pytest -p no:cacheprovider -W error -v test_x18a.py
"""
import copy
import csv
import json
import re
import subprocess
from fractions import Fraction as Fr
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
LEAN = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
BANNED = "".join(map(chr, (111, 114, 120)))
MAIN = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"


def load(name):
    with (HERE / name).open() as f:
        return json.load(f)


@pytest.fixture(scope="session", autouse=True)
def clean_bytecode():
    yield
    for p in HERE.rglob("*.pyc"):
        p.unlink()
    for d in sorted(HERE.rglob("__pycache__"), key=lambda p: len(p.parts), reverse=True):
        d.rmdir()


def test_lead_flux_space_and_unique_flux():
    a = load("audit_flux.json")["410_4_6"]
    assert (a["chi"], a["c2_squared"], a["rank_L"]) == (840, 760, 29)
    assert a["smith_L_ones"] == 16 and a["smith_L_nontrivial"] == [2] * 10 + [4, 4, 2314944]
    assert a["abs_disc_L"] == 37928042496 == 2 ** 10 * 16 * 2314944
    assert a["symmetric_constraint_rank"] == 24 and a["symmetric_flux_dim"] == 5
    assert a["index_rank_on_symmetric"] == 5 and a["target_solution_kernel_dim"] == 0
    assert a["U1_rows_redundant"] and a["target_satisfies_relations"]
    assert all(a["anomalies_vanish_identically"].values()) and len(a["anomalies_vanish_identically"]) == 5
    assert a["1p_literal_equals_residual_on_symmetric"]
    assert a["S31_is_toric_V(f0,t)"] and a["S32_is_toric_V(e1,f0)"]
    assert a["G_squared"] == "654253/64304" and a["formal_N_D3"] == "3847027/128608"
    assert Fr(a["formal_N_D3"]) == 35 - Fr(a["G_squared"]) / 2
    assert a["x_integral_on_L"] and a["order_x_mod_L"] == 385824 and a["x_squared_vertical"] == "12486189/64304"
    assert a["chiralities"] == {"2_1": "-3", "2_2": "0", "3_1": "3", "3_2": "0", "3_3": "3", "3_4": "0",
                                "32": "-3", "1p": "0", "1m": "3"}


def test_graph_free_witnesses_lead():
    a = load("audit_flux.json")["410_4_6"]
    w = a["witnesses"]
    toric = {k: v for k, v in w.items() if v["kind"] == "toric"}
    assert sorted(toric) == ["V(t,u1,u2)", "V(t,u1,y)", "V(t,u2,u8)", "V(t,u5,y)", "V(t,u8,y)"]
    for v in toric.values():
        assert not v["x_integral"] and v["non_vertical"] and v["adjunction_ok"]
        assert Fr(v["x"]) == Fr(v["G"]) + Fr(v["c2"]) / 2
        assert Fr(v["remainder_square"]) > 0  # Hodge-Riemann
    t12 = w["V(t,u1,u2)"]
    assert (t12["G"], t12["c2"], t12["x"], t12["self_intersection"]) == ("20483/96456", "-2", "-75973/96456", "2")
    assert w["V(t,u2,u8)"]["x"] == t12["x"] and w["V(t,u5,y)"]["x"] == "-2756/4019"
    # 18A's graph table, reproduced
    assert (w["C_u1"]["G"], w["C_u1"]["c2"], w["C_u1"]["x"]) == ("157199/385824", "5", "1121759/385824")
    assert (w["C_u5"]["G"], w["C_u5"]["c2"], w["C_u5"]["x"]) == ("-54409/128608", "1", "9895/128608")
    a5 = [[2, -1, 0, 0, 0], [-1, 2, 0, -1, 0], [0, 0, 2, 0, -1], [0, -1, 0, 2, -1], [0, 0, -1, -1, 2]]
    assert [[int(x) for x in r] for r in a["glue"]["toric"]["intersection_matrix_in_Y"]] == a5


def test_family_line():
    fam = load("audit_flux.json")["410_4_6"]["family_line_n_over_3_times_target"]
    assert fam["L"]["smallest_positive_n"] == 1
    assert fam["L+graph"] == {"n_mod": 1157472, "smallest_positive_n": 578736}  # 18A m1
    assert fam["L+toric"]["smallest_positive_n"] == 289368 > fam["max_n_nonnegative_tadpole"] == 7


def test_fallbacks_and_orientations():
    af = load("audit_flux.json")
    b = af["410_2_3"]
    assert b["chi"] == 768 and b["G_squared"] == "114068652/8665907" and b["formal_N_D3"] == "220274698/8665907"
    assert b["witnesses"]["C_u1"]["x"] == "43346197/17331814"  # 18A C2
    assert b["n_toric_witnesses"] == b["n_toric_nonintegral"] == b["n_toric_nonvertical"] == 3
    assert b["family_line_n_over_3_times_target"]["L+graph"] is None
    s356, s420 = af["356_1_0"], af["420_0_4"]
    assert s356["formal_N_D3"] == "4413827/140996" and s356["n_toric_nonintegral"] == 14
    assert s356["family_line_n_over_3_times_target"]["L+toric"] is None
    assert s356["forced_singular_strata"] == []
    assert s420["forced_singular_strata"] == [["t", "u2", "u8", "y"]] and s420["n_toric_nonintegral"] == 3
    o = af["orientations"]
    assert o["410_6_4"] == [["t", "u1", "u2", "y"], ["t", "u2", "u8", "y"]]
    assert o["410_6_5"] == [["t", "u1", "u3", "y"], ["t", "u3", "u8", "y"]]
    assert o["410_4_6"] == o["410_5_6"] == o["410_2_3"] == o["410_3_2"] == []


def test_primitivity_and_parity():
    a = load("audit_flux.json")["410_4_6"]
    p = a["primitivity"]
    assert p["kernel_dim_modulo_linear_equivalence"] == 8 and p["base_pullbacks_in_kernel"]
    assert not p["kernel_equals_base_pullbacks"] and p["interior_primitivity_excluded"]
    r = a["m1_ruling_curve"]
    assert r["zero_area_on_kernel"] and r["d1_W2_W3_base_degree"] == "1"
    assert a["z2_parity_residues"] == [1, 0, 1, 0, 1, 0, 1, 0, 1]


def test_remainder_lift():
    lf = load("lift.json")
    for key, r in lf.items():
        assert r["c2_vertical_on_witnesses"]
        assert not r["cases"]["toric"]["explicit_integral_lift_exists"]
        for cc in r["cases"].values():
            assert cc["span_necessary_test"]["n_survivors"] == 0
            if cc["explicit_integral_lift_exists"]:
                assert cc["n_lifts_with_nonnegative_N_D3"] == 0
    assert lf["410_4_6"]["cases"]["toric+C_u1"]["explicit_integral_lift_exists"]
    assert lf["410_4_6"]["cases"]["toric+C_u1"]["span_necessary_test"]["points_in_ellipsoid"] > 5 * 10 ** 6
    g = load("audit_flux.json")["410_4_6"]["glue"]["toric"]
    assert Fr(g["min_remainder_square_integrality_only"]) < 1 < Fr(g["tadpole_budget_2N0"])


def test_fibral_section_crosscheck_18B_method():
    fb = load("fibral.json")
    assert "159077e" in fb["method_source"]
    a = fb["410_4_6"]
    assert a["n_toric_3faces"] == 192 and a["n_fractional_contained_generically"] == 5
    row = [r for r in a["faces"] if r["face"] == ["e1", "u1", "y"]][0]
    assert row["x"] == "21009/128608" and row["odd_primary_denominator"] == 4019
    assert row["n_monomials_to_switch_off"] == 1 and row["coefficients_to_switch_off"] == [7]
    assert 4019 in a["odd_primary_detected_by_fibral_section"] and 12057 in a["odd_primary_detected_by_fibral_section"]
    tu = load("smooth_tuned_410_4_6_e1_u1_y_p32003.json")
    assert tu["tuned_face"] == ["e1", "u1", "y"] and tu["switched_off"] == 1 and tu["n_terms"] == 128
    assert tu["all_charts_certified"] and tu["n_certified"] == tu["n_cones"] == 82
    assert tu["P_vanishes_identically_on_graph_surface"]
    lf = load("lift.json")["410_4_6"]["cases"]["toric+V(e1,u1,y)"]
    assert lf["explicit_integral_lift_exists"] and lf["n_lifts_with_nonnegative_N_D3"] == 0
    assert lf["span_necessary_test"]["n_survivors"] == 0


def test_volumes_and_unification():
    v = load("volumes.json")
    j = v["J_eq"]
    assert j["all_walls_ge_1"] and (j["tau_W2"], j["tau_W3"], j["tau_Kbar"]) == ("3/2", "3/2", "111/4")
    assert j["b_J2"] == "215/2" and j["alpha1_inv_over_alpha2_inv"] == "43"
    assert v["assignments"]["4_6"]["lower_bound_W2"] == "3/2" and v["assignments"]["2_3"]["lower_bound_W2"] == "5"
    lp = v["unification_LP"]
    assert (lp["general_min_ratio"], lp["slice_min_ratio"]) == ("11/5", "29/5")
    assert v["QSM_like_check_alpha1_over_alpha2"] == "1"
    assert lp["min_ratio_if_d_i_identically_zero"]["8"] == "1"


def test_topology():
    t = load("topology.json")
    assert t["assignments_tested"] == 42 and t["closed_formula_agrees_everywhere"]
    assert t["euler_relation_holds_everywhere"]
    b = t["batyrev_4_6"]
    assert b["batyrev_formulas_applicable"] and b["reflexive"] and not b["minus_K_X_nef"]
    assert (b["h11"], b["h21"], b["h31"], b["h22"], b["chi_from_hodge"]) == (11, 0, 121, 572, 840)
    assert not t["batyrev_2_3"]["batyrev_formulas_applicable"]
    lead = [r for r in t["per_assignment"] if (r["W2"], r["W3"]) == (4, 6)][0]
    assert lead["chi_localization"] == lead["chi_closed_formula"] == "840" and lead["c2sq_localization"] == "760"


def test_flatness_screen():
    f = load("flatness.json")
    assert f["4_6"]["section_counts"] == {"1": 13, "10": 14, "2": 11, "3": 5, "5": 18, "6": 18, "7": 14, "8": 18, "9": 18}
    assert f["4_6"]["flags"] == [] and f["2_3"]["flags"] == []
    zero = {tuple(r["base_cone"]): r["d_identically_zero"] for r in f["4_6"]["forced_zero"]}
    assert zero[(1, 2)] == zero[(2, 8)] == [1, 2, 3]
    assert zero[(1,)] == zero[(5,)] == zero[(8,)] == [3]


@pytest.mark.parametrize("name,cones,terms", [("410_4_6_graph5", 82, 129), ("410_4_6_graph1", 82, 129),
                                               ("410_2_3_graph1", 94, 117)])
def test_smoothness_replay(name, cones, terms):
    s = load(f"smooth_{name}_p32003.json")
    assert s["prime"] == 32003 and s["fan_matches_18A"] and s["all_charts_certified"]
    assert s["n_cones"] == s["n_certified"] == len(s["charts"]) == cones
    assert s["n_terms"] == s["n_anticanonical_monomials"] == terms
    assert s["P_vanishes_identically_on_graph_surface"]
    covered = set()
    for ch in s["charts"]:  # every forced zero is justified by an earlier certified chart
        cone = frozenset(ch["cone"])
        for z in ch["forced_zero"]:
            assert any(cone - c == {z} for c in covered)
        if ch["unit"]:
            covered.add(cone)


def test_x18a_clean_replay():
    r = load("rerun_x18a.json")
    assert r["head"] == r["audited_commit"] == "47eea863d50ee55289a53c71a212776c29d65aab"
    assert r["main_is_ancestor"] and r["quarantined_not_ancestors"] and r["commits_main_to_audited"] == "1"
    assert r["files_changed_outside_18A_folder"] == [] and not r["banned_token_in_commit_messages"]
    assert r["mirror_diff_r_returncode"] == 0 and r["mirror_diff_r_output"] == ""
    assert r["files_with_control_characters"] == [] and r["files_with_banned_token"] == []
    assert r["pytest"]["returncode"] == 0 and r["pytest"]["counts"] == {"passed": 13}
    assert r["reproduce_check"]["returncode"] == 0 and r["reproduce_check"]["counts"] == {"passed": 13}
    lean = r["lean"]
    assert lean["returncode"] == 0 and len(lean["theorems"]) == 7 and lean["warnings"] == 0
    assert lean["sorry"] == 0 and not lean["native_decide"] and lean["axioms_standard"]
    assert list(lean["mutations"].values()) == ["rejected"] * 3
    assert len(r["json_mutations"]) == 3
    assert all(m["caught"] and m["restored_byte_identical"] for m in r["json_mutations"])
    assert r["clone_clean_after_mutations"]


def test_live_recomputation():
    """Recompute the unique flux and the T12 / V5 / C1 pairings from scratch."""
    from audit_flux import T
    from core import Core
    from lift import unique_flux
    from ring import add, lin, mul

    c = Core(4, 6, 410)
    G = unique_flux(c)
    gv = c.full_vec(G)
    assert c.pair(G, gv) == Fr(654253, 64304)
    ch = c.amb.chern_Y()
    for cls, x in ((T("t", "u1", "u2"), Fr(-75973, 96456)), (T("t", "u5", "y"), Fr(-2756, 4019)),
                   (mul(lin({"u1": 1}), lin({"x": 1}), add(lin({"y": 1}), lin({"f1": 1}), lin({"f2": 1}))),
                    Fr(1121759, 385824))):
        assert c.pair(G, c.pair_vec_X(cls)) + c.amb.integrate_X(mul(cls, ch[2])) / 2 == x


def test_handoff_consistency_and_mutations():
    from handoff import build, render_decisions, verify
    h = load("handoff.json")
    expected = build()
    verify(h, expected)
    with (HERE / "decisions.tsv").open() as f:
        assert f.read() == render_decisions()
    assert h["severity_tally"] == {"CRITICAL": 2, "MAJOR": 1, "MINOR": 3, "OPEN": 2, "VERIFIED_PASS": 5}
    assert sum(h["severity_tally"].values()) == len(h["claims"]) == 13
    assert h["lead_410_4_6"]["x_T12"] == load("audit_flux.json")["410_4_6"]["witnesses"]["V(t,u1,u2)"]["x"]
    caught = 0
    for path, value in ((("lead_410_4_6", "x_T12"), "-75972/96456"), (("lead_410_4_6", "G_squared"), "654254/64304"),
                        (("lead_410_4_6", "chi"), 841), (("volumes", "ratio_lower_bound_slice"), "6"),
                        (("lift", "410_4_6", "toric+C_u1", "span_survivors"), 1),
                        (("x18a_rerun", "pytest_passed"), 12), (("lead_410_4_6", "flux_unique"), 1)):
        m = copy.deepcopy(h)
        node = m
        for k in path[:-1]:
            node = node[k]
        node[path[-1]] = value
        with pytest.raises(AssertionError, match="handoff differs"):
            verify(m, expected)
        caught += 1
    assert caught == 7


def test_lean_audit_certificates():
    code = (HERE / "Audit.lean").read_text()
    stripped = re.sub(r"/-.*?-/|--[^\n]*", "", code, flags=re.S)
    assert not re.search(r"\bsorry\b|\bnative_decide\b|\badmit\b", stripped)
    assert "version 4.36.0" in subprocess.check_output([str(LEAN), "--version"], text=True)
    env = {"ELAN_OFFLINE": "1", "PATH": "/usr/bin:/bin"}
    r = subprocess.run([str(LEAN), str(HERE / "Audit.lean")], capture_output=True, text=True, env=env)
    out = r.stdout + r.stderr
    assert r.returncode == 0 and "warning" not in out and "error" not in out
    theorems = re.findall(r"^theorem (\w+)", code, re.M)
    assert len(theorems) == 18
    axioms = set()
    for g in re.findall(r"depends on axioms: \[(.*?)\]", out):
        axioms.update(g.split(", "))
    assert axioms <= {"propext", "Classical.choice", "Quot.sound"}
    assert out.count("depends on axioms") + out.count("does not depend on any axioms") == 18
    for before, after in (("96456 * k ≠ 20483 - 96456", "96456 * k ≠ 96456 - 96456"),
                          ("289368 ≤ n := by", "289369 ≤ n := by"),
                          ("(11 / 5) * (t / 2) ≤", "(12 / 5) * (t / 2) ≤"),
                          ("(3 / 5 : Rat) * (215 / 2) = 43 * (3 / 2)", "(3 / 5 : Rat) * (215 / 2) = 44 * (3 / 2)")):
        assert code.count(before) == 1, before
        m = subprocess.run([str(LEAN), "--stdin"], input=code.replace(before, after), capture_output=True,
                           text=True, env=env)
        assert m.returncode != 0 and "error" in m.stdout, after


def test_hygiene():
    files = [p for p in HERE.rglob("*") if p.is_file() and p.suffix != ".pyc"]
    assert files
    for p in files:
        raw = p.read_bytes()
        assert BANNED.encode() not in raw.lower(), p.name
        assert BANNED not in p.name.casefold()
        if p.suffix in {".py", ".json", ".md", ".tsv", ".lean"}:
            text = raw.decode("utf-8")
            assert not any((ord(ch) < 32 and ch not in "\n\t") or ord(ch) == 127 for ch in text), p.name
        if p.suffix == ".json":
            def reject(constant):
                raise ValueError(constant)
            json.loads(raw, parse_constant=reject)
    with (HERE / "decisions.tsv").open() as f:
        rows = list(csv.reader(f, delimiter="\t"))
    assert len(rows) == len({tuple(r) for r in rows}) and len({r[0] for r in rows}) == len(rows)
    with (HERE / "inputs" / "provenance.tsv").open() as f:
        prov = list(csv.DictReader(f, delimiter="\t"))
    import hashlib
    for row in prov:
        if row["kind"] == "file":
            with (HERE / row["path"]).open("rb") as g:
                assert hashlib.sha256(g.read()).hexdigest() == row["sha256"], row["path"]
    report = (HERE / "report.md").read_text()
    for label in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"):
        assert label in report
    assert report.rstrip().split("\n## ")[-1].startswith("Honest Open Limits")
    assert "Certified" in report and "Numerical" in report
    git = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=HERE, capture_output=True, text=True)
    if git.returncode == 0:
        for q in ("c3c4dca", "a0a5f68", "417c8be"):
            assert subprocess.run(["git", "merge-base", "--is-ancestor", q, "HEAD"], cwd=HERE).returncode == 1
        msg = subprocess.check_output(["git", "log", "--format=%B", f"{MAIN}..HEAD"], cwd=HERE, text=True)
        assert BANNED not in msg.casefold()
