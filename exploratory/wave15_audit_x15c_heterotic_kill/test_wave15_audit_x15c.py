"""Tests for the X15C audit.  Run from this folder:

    python3 -m pytest -p no:cacheprovider -W error -q

Every test runs; none is skipped.  The Lean tests call the pinned 4.36.0 binary offline.
"""

from __future__ import annotations

import csv
import json
import os
import re
import subprocess
import tempfile
from pathlib import Path

import pytest

import cech_dp6
import calculate_audit
import generic_witness
import secondary_checks as sec
import x15c_core as core

HERE = Path(__file__).resolve().parent
LEAN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
LEAN_FILE = HERE / "AuditX15C.lean"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
BANNED = chr(111) + chr(114) + chr(120)
TEXT_SUFFIXES = {".py", ".lean", ".md", ".json", ".tsv"}


@pytest.fixture(scope="session", autouse=True)
def _remove_bytecode():
    yield
    for pyc in HERE.rglob("*.pyc"):
        pyc.unlink()
    for cache in sorted(HERE.rglob("__pycache__"), reverse=True):
        if cache.is_dir() and not any(cache.iterdir()):
            cache.rmdir()


def _lean_env():
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return env


def _run_lean(path):
    return subprocess.run([str(LEAN), str(path)], capture_output=True, text=True,
                          env=_lean_env(), cwd=str(path.parent), check=False)


@pytest.fixture(scope="module")
def results():
    text = (HERE / "audit_results.json").read_text()

    def bad_constant(name):
        raise ValueError(f"non-strict JSON constant {name}")

    return json.loads(text, parse_constant=bad_constant)


@pytest.fixture(scope="module")
def pi_pos():
    pi = core.permutation_from_AN()
    return pi, core.cycle_positions(pi)[1]


# ---------------------------------------------------------------------------
# Core recomputation
# ---------------------------------------------------------------------------


def test_cycle_det_and_euler_characters(pi_pos):
    pi, pos = pi_pos
    cyc = core.cycle_positions(pi)[0]
    assert [i + 1 for i in cyc] == core.PAPER_CYCLE
    assert core.det4(core.A_N) == 1
    assert core.perm_sign(pi) == -1
    assert core.euler_characters(pos) == [0, 2, 3, 4, 6, 8, 9, 10]


def test_twist_is_unique_chi_1(pi_pos):
    pi, _ = pi_pos
    a34 = [0, 2, 6, 8, 9, 10]
    assert core.det_character_raw(a34, pi) == 7
    assert core.twist_solutions(7) == [1]
    assert (7 + 5 * 11) % 12 == 2  # chi_-1 leaves det nontrivial


def test_raw_kernel_and_both_twist_rules(pi_pos):
    pi, pos = pi_pos
    per_char, ranks, total, npairs = core.raw_kernel_characters([0, 2, 6, 8, 9, 10], pi, pos)
    assert [ranks[c] for c in range(12)] == [2, 1, 2, 1, 2, 1, 2, 1, 2, 1, 1, 0]
    assert total == 16 and npairs == 18
    raw = core.multiset_from_counts(per_char)
    assert raw == [10, 11]
    assert core.shift(raw, -2) == [8, 9]
    assert core.shift(raw, 2) == [0, 1]


@pytest.mark.parametrize("k,rule,higgs,triplet", [
    (4, "consistent", 0, 1), (8, "consistent", 0, 0),
    (4, "paper_plus2", 1, 0), (8, "paper_plus2", 1, 0)])
def test_five_sector(pi_pos, k, rule, higgs, triplet):
    pi, pos = pi_pos
    s = core.spectrum(3, 4, k, rule, None, pi, pos)
    assert s["exotic_10_pairs"] == 0
    assert (s["N_Higgs_pairs"], s["N_triplet_pairs"]) == (higgs, triplet)
    an = core.hypercharge_anomaly_sums(s["counts"])
    assert an["net"] == {"Q": 3, "u^c": 3, "e^c": 3, "d^c": 3, "L": 3}
    assert [an[x] for x in ("grav_grav_Y", "Y_cubed", "SU3_SU3_Y", "SU2_SU2_Y", "SU3_cubed")] == [0] * 5


def test_family_scan_live_matches_json(results):
    fam = calculate_audit.family_scan()
    assert fam["ten_sector_clean_count"] == 43
    assert fam["paper_rule_mssm"] == calculate_audit.PAPER["published_mssm_table"]
    assert fam["consistent_rule_mssm"] == []
    assert fam["opposite_pairing_consistent_rule_mssm"] == []
    assert fam["consistent_rule_ten_clean_classes"] == {"H0_T0": 29, "H0_T1": 12, "H1_T1": 2}
    assert [m["model"] for m in fam["consistent_rule_models_with_a_higgs_pair"]] == [[2, 8, 6], [4, 10, 6]]
    assert json.loads(json.dumps(calculate_audit.jsonable(fam))) == results["family_scan"]


def test_no_self_consistent_convention_reproduces_paper():
    alt = calculate_audit.convention_alternatives([10, 11], [0, 2, 6, 8, 9, 10])
    assert alt["any_self_consistent_row_matches_both"] is False
    printed = [r for r in alt["rows"] if not r["internally_consistent"] and r["matches_both"]]
    assert len(printed) == 1
    assert alt["paper_s_11_argument_reproduced"] == {
        "c18_has_one_11": True, "s2_dual_has_no_11": True, "s2_undualized_would_have_11": True}


def test_cech_dp6():
    summ = cech_dp6.summary(cech_dp6.run())
    assert summ["n_disjoint_pairs_h1_eq_1"] == 9
    assert summ["n_adjacent_pairs_h1_eq_0"] == 6
    assert summ["riemann_roch_matches_weight0"] is True
    assert summ["all_rotations_act_by_plus_one"] is True
    assert all(h["wedge_sign"] == -1 and h["cocycle_sign"] == "-1" and h["total"] == "1"
               for h in summ["half_turn_on_opposite_pairs"])


# ---------------------------------------------------------------------------
# Persistence and the generic witness
# ---------------------------------------------------------------------------


def test_persistence_vanishings():
    pv = sec.persistence_vanishings()
    assert all(v is True for k, v in pv.items() if k.startswith("P") and isinstance(v, bool))
    assert pv["P6_h1_wedge2Edual_total"] == 18
    assert (pv["h0_Z_2L"], pv["h0_X_L2"], pv["h0_X_G_tensor_L"]) == (361, 312, 372)
    nat = calculate_audit.naturality_inputs()
    assert all(v is True for k, v in nat.items() if k != "conclusion")


def test_witness_branch_34_live():
    r = generic_witness.Witness(3, 4, seed=1034).run()
    assert r["annihilating_family_dim"] == 11
    assert r["h0_X_F"] == 6
    assert r["rank_onto_H0_2L_mod_f"] == 361 == r["target_dim_Z"]
    assert r["h1_X_Vraw_tensor_L"] == 0
    assert r["other_two_euler_vectors_not_killed"] == [True, True]


def test_witness_all_branches_recorded(results):
    w = results["generic_witness"]
    assert w["prime"] % 12 == 1
    assert len(w["branches"]) == 28 and w["all_branches_pass"] is True
    assert {(b["n1"], b["n2"]) for b in w["branches"]} == {
        (a, b) for i, a in enumerate(core.S8_EXPECTED) for b in core.S8_EXPECTED[i + 1:]}


# ---------------------------------------------------------------------------
# Secondary claims
# ---------------------------------------------------------------------------


def test_secondary_claims_live():
    st = sec.stabilizer_analysis()
    assert st["generic_stabilizer_order"] == 24 and st["stabilizer_dets"] == [1]
    assert st["Z12_inside_stabilizer"] == 12
    sp = sec.stationary_point_check()
    assert sp["numerator_matches_15C_display"] and sp["each_basis_term_strictly_decreasing_for_x,b,t>0"]
    assert sp["monotonicity_can_fail_if_x<0_example"]
    ap = sec.alpha_prime_cubed_check()
    assert ap["heterotic_T_plus_Tbar_exponent"] == -3
    assert ap["no_scale_break_matches_-m(m-1)t^-m"]
    g = sec.beta_and_helicities(0, 1)
    assert g["helicities"] == 252 and [str(x) for x in g["b"]] == ["32/5", "0", "-2"]
    pf = sec.pfaffian_bookkeeping()
    assert pf["all_line_pfaffians_forced_zero"] and pf["degree_one_quotient_curves"] == 6
    assert pf["conic_quotient_count"] == 12 and pf["conic_twisted_map_dims"] == [2, 2]
    assert sec.hidden_wilson_class_count() == 270


def test_core_block_recorded(results):
    c = results["core"]
    assert c["raw_block_ranks_34"] == [2, 1, 2, 1, 2, 1, 2, 1, 2, 1, 1, 0]
    assert c["raw_kernel_34"] == [10, 11] and c["twists_34"] == [1]
    assert (c["dual_consistent_34"], c["dual_paper_plus2_34"]) == ([8, 9], [0, 1])
    assert c["det_raw_equals_n1_plus_n2_all_branches"] is True


def test_grades_and_verdict(results):
    assert results["headline_verdict"] == "CONFIRMED_CERTIFIED_OBSTRUCTION"
    assert results["discrepancy"]["case"] == "a"
    grades = {g["id"]: g for g in results["grades"]}
    assert all(g["evidence"] is True for g in grades.values())
    assert grades["S4"]["grade"] == "MINOR"
    assert all(g["grade"] == "VERIFIED_PASS" for k, g in grades.items() if k != "S4")
    assert all(g["scripts"] for g in grades.values())
    assert results["nearby_rescue"]["recommended"] is None


# ---------------------------------------------------------------------------
# Deliverable hygiene
# ---------------------------------------------------------------------------


def _deliverables():
    return sorted(p for p in HERE.iterdir() if p.is_file() and p.suffix in TEXT_SUFFIXES)


def test_banned_token_absent():
    files = _deliverables()
    assert len(files) >= 9
    for p in files:
        assert BANNED not in p.read_text().lower(), p.name
        assert BANNED not in p.name.lower()


def test_no_binary_files():
    assert all(p.suffix in TEXT_SUFFIXES for p in HERE.iterdir() if p.is_file())


def test_decisions_tsv_unique_rows():
    with open(HERE / "decisions.tsv", newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    assert rows[0] == ["id", "decision", "rationale", "evidence"]
    body = [tuple(r) for r in rows[1:]]
    assert len(body) >= 8
    assert len(body) == len(set(body))
    assert len({r[0] for r in body}) == len(body)
    assert all(len(r) == 4 and all(c.strip() for c in r) for r in body)


def test_report_structure_and_links():
    text = (HERE / "report.md").read_text()
    assert "## Executive verdict" in text
    assert "## Honest Open Limits" in text
    assert "CONFIRMED_CERTIFIED_OBSTRUCTION" in text
    links = re.findall(r"\]\((file://[^)\s]+)\)", text)
    assert links
    for link in links:
        assert (HERE / Path(link).name).exists(), link
    other = re.findall(r"\]\(((?!file://|https://)[^)]+)\)", text)
    assert other == []


# ---------------------------------------------------------------------------
# Lean: clean compile, axioms, and live mutation rejection
# ---------------------------------------------------------------------------


def test_lean_source_hygiene():
    src = LEAN_FILE.read_text()
    assert [ln for ln in src.splitlines() if ln.startswith("import")] == ["import Init"]
    assert "sorry" not in src and "native_decide" not in src and "admit" not in src
    assert "set_option warningAsError true" in src


def test_lean_compiles_clean_with_allowed_axioms():
    res = _run_lean(LEAN_FILE)
    out = res.stdout + res.stderr
    assert res.returncode == 0, out
    assert "warning" not in out.lower() and "error" not in out.lower()
    theorems = re.findall(r"^theorem (\w+)", LEAN_FILE.read_text(), flags=re.M)
    assert len(theorems) == 22
    for name in theorems:
        assert f"'AuditX15C.{name}'" in out
    for line in out.splitlines():
        m = re.search(r"depends on axioms: \[(.*)\]", line)
        if m:
            assert {a.strip() for a in m.group(1).split(",")} <= ALLOWED_AXIOMS, line


MUTATIONS = [
    ("raw_kernel", "theorem raw_kernel_34 : rawKernel A34 = [10, 11]",
     "theorem raw_kernel_34 : rawKernel A34 = [9, 11]", "raw_kernel_34"),
    ("dual_sign", "theorem dual_consistent_34 : dualConsistent A34 = [8, 9]",
     "theorem dual_consistent_34 : dualConsistent A34 = [0, 1]", "dual_consistent_34"),
    ("scan_nonempty", "theorem consistent_rule_has_no_mssm : scan dualConsistent = []",
     "theorem consistent_rule_has_no_mssm : scan dualConsistent = [(3, 4, 4)]",
     "consistent_rule_has_no_mssm"),
    ("twist", "theorem twist_unique_34 : twists A34 = [1]",
     "theorem twist_unique_34 : twists A34 = [11]", "twist_unique_34"),
    ("definition_flip", "(rawKernel A).map (fun c => (c + 24 - 2 * twistOf A) % 12)",
     "(rawKernel A).map (fun c => (c + 2 * twistOf A) % 12)", "dual_consistent_34"),
    ("orbit_sign", "def rowOf (p : Nat × Nat) : Eis × Int := (Eis.add (omInv p.1) (omInv p.2), sgn p.1 + sgn p.2)",
     "def rowOf (p : Nat × Nat) : Eis × Int := (Eis.add (omInv p.1) (omInv p.2), sgn p.1 - sgn p.2)",
     "raw_block_ranks_34"),
]


def test_lean_mutations_are_rejected():
    src = LEAN_FILE.read_text()
    with tempfile.TemporaryDirectory() as tmp:
        procs = []
        for label, old, new, expect in MUTATIONS:
            assert src.count(old) == 1, label
            path = Path(tmp) / f"Mut_{label}.lean"
            path.write_text(src.replace(old, new))
            procs.append((label, expect, subprocess.Popen(
                [str(LEAN), str(path)], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                text=True, env=_lean_env(), cwd=tmp)))
        for label, expect, proc in procs:
            out, _ = proc.communicate()
            assert proc.returncode != 0, label
            assert "error: Tactic `decide` proved that the proposition" in out, label
            # the rejected theorem is admitted only through error recovery (sorryAx)
            pattern = rf"'AuditX15C\.{expect}' depends on axioms: \[[^\]]*sorryAx"
            assert re.search(pattern, out), (label, out[-2000:])
