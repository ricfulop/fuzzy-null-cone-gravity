"""Tests for the X21G audit: every handoff field (with one live mutation per field), the
headline numbers, provenance and hygiene. Run: pytest -p no:cacheprovider -W error -v test_x21g.py
"""
import ast
import copy
import csv
from fractions import Fraction as Q
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import subprocess
import sys

sys.dont_write_bytecode = True

import pytest  # noqa: E402

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

import certs_x  # noqa: E402
import gate_x  # noqa: E402
import lean_x  # noqa: E402
import observable_x  # noqa: E402
from x21g_common import AUDITED, BASE, GATE, LAM, PI_HI, T6, beta_l2  # noqa: E402

TOKEN = chr(111) + chr(114) + chr(120)
HANDOFF = json.loads((ROOT / "wave23_handoff.json").read_text())
TOL = 1e-9


# ------------------------------------------------------------------ fixtures and helpers

def _cleanup():
    for dp, dn, fn in os.walk(ROOT, topdown=False):
        for f in fn:
            if f.endswith(".pyc"):
                os.remove(os.path.join(dp, f))
        for d in dn:
            if d == "__pycache__":
                p = os.path.join(dp, d)
                for f in os.listdir(p):
                    os.remove(os.path.join(p, f))
                os.rmdir(p)


@pytest.fixture(scope="session", autouse=True)
def teardown_bytecode():
    yield
    _cleanup()


def strict_load(path):
    def bad(c):
        raise ValueError(f"non-finite constant {c} in {path}")
    return json.loads(Path(path).read_text(), parse_constant=bad)


def rj(rel):
    return strict_load(ROOT / rel)


def tsv(rel):
    with (ROOT / rel).open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def leaves(obj, path=()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from leaves(v, path + (k,))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from leaves(v, path + (i,))
    else:
        yield path, obj


def same(a, b):
    if isinstance(a, bool) or isinstance(b, bool):
        return a is b
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        if isinstance(a, int) and isinstance(b, int):
            return a == b
        return math.isclose(a, b, rel_tol=TOL, abs_tol=0.0)
    return type(a) is type(b) and a == b


def compare(got, want, path=()):
    """Return the list of paths where got differs from want (structure, keys, values)."""
    errs = []
    if isinstance(want, dict):
        if not isinstance(got, dict) or set(got) != set(want):
            return [path]
        for k in want:
            errs += compare(got[k], want[k], path + (k,))
        return errs
    if isinstance(want, list):
        if not isinstance(got, list) or len(got) != len(want):
            return [path]
        for i, (g, w) in enumerate(zip(got, want)):
            errs += compare(g, w, path + (i,))
        return errs
    return [] if same(got, want) else [path]


# ------------------------------------------------------------------ independent expectation

def expected_handoff():
    one = rj("results/one_loop.json")
    reach = rj("results/reach.json")
    sup = rj("results/support.json")
    lp = rj("results/joint_lp.json")["results"]
    rep = rj("results/replay.json")
    lean = rj("lean/status.json")
    certs = certs_x.run()                      # live exact recheck
    gate = gate_x.run()                        # live gate integrity
    obs = observable_x.run()                   # live observable recomputation
    find = tsv("findings.tsv")
    sev21 = {r["id"]: r["severity"] for r in find if r["source"] == "21G"}
    sevau = {r["id"]: r["severity"] for r in find if r["source"] == "audit"}
    tally = {k: 0 for k in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")}
    for r in find:
        tally[r["severity"]] += 1
    lam = float(LAM)
    # physics consistency of the one-loop record: S = lambda (S_A + 2 ln E S_B), E = 1/100
    cf3 = one["cf3"]
    assert math.isclose(cf3["S_nominal"], lam * (cf3["S_A_per_lambda"] + 2 * math.log(0.01) * cf3["S_B_per_lambda"]),
                        rel_tol=1e-12)
    # certified floor recomputed exactly: (1/6 + (3/4)^5/3) * 4 / pi_hi
    floor = float((Q(1, 6) + Q(3, 4) ** 5 / 3) * 4 / PI_HI)
    viol = reach["higher_local_terms"]["violation_projection_cf3"]
    reverse_ok = cf3["S_nominal"] < viol["reverse_T6"]
    g0e_ok = cf3["S_nominal"] < viol["negative_g0_eighth"]
    g2_ok = one["cf5"]["S_nominal"] < reach["higher_local_terms"]["violation_projection_cf5"]["negative_g2_only"]
    assert (reverse_ok, g0e_ok, g2_ok) == (False, True, False)
    gate_ok = all(gate[k] for k in ("D18_prose_only", "S3Beta22_frozen_at_gate", "design_gate.json_unchanged_after_gate",
                                    "reachability.py_unchanged_after_gate", "reachability_letter_met",
                                    "gate_is_ancestor_of_audited"))
    files = HANDOFF_FILES
    return {
        "schema_version": 1,
        "wave": "22",
        "audit": "X21G",
        "audited_track": "21G",
        "commits": {"base": BASE, "audited": AUDITED, "gate": GATE},
        "core_link": "Link 1 / Gate 3",
        "also_informs": ["Link 3 C5", "Link 4"],
        "one_line_verdict": ("21G arithmetic reproduces exactly; Einstein-pole cancellation TREE-ONLY; "
                             "physical reach NOT ACHIEVABLE in the capped complete-spin IR-safe class"),
        "gate_integrity": "VERIFIED_PASS" if gate_ok else "FAIL",
        "pole_cancellation": "TREE-ONLY" if cf3["S_B_per_lambda"] != 0 else "CONFIRMED",
        "certificates": "VERIFIED_PASS" if not certs["mismatches"] else "MISMATCH",
        "physical_reach": "NOT ACHIEVABLE" if floor > 0.125 and floor / lam > 1000 * 0.125 else "OPEN",
        "observable_map": "VERIFIED_PASS" if obs["max_abs_log10_difference_vs_audited"] < 1e-9
        and all(obs["powers_match"].values()) else "CHECK",
        "no_high_gap_probe": "CONFIRMED" if obs["thresholds"]["log10_coefficient_needed_for_LVK_quartic_at_gap"]["illustrative_string"] > 100 else "AMEND",
        "c5_interface": "COMPLETE-AND-TESTABLE; VALIDATION UNSATISFIABLE IN CURRENT METHOD CLASS",
        "link1_recommendation": "RE-SCOPE C5 TO AN INCLUSION-ONLY CONSISTENCY TEST AND STOP DRILLING THE CAPPED ISLAND",
        "link4_statement": ("No Link 1 coefficient can supply an experimental falsifier for any gap above "
                            "about 1e-18 GeV; LVK reaches M below about 1e-20 GeV |c|^(1/p)."),
        "severity_21G": sev21,
        "severity_audit": sevau,
        "tally": tally,
        "one_loop": {
            "cf3_S_A_per_lambda": cf3["S_A_per_lambda"],
            "cf3_S_B_per_lambda": cf3["S_B_per_lambda"],
            "cf3_source_nominal": cf3["S_nominal"],
            "cf5_source_nominal": one["cf5"]["S_nominal"],
            "g0_column": one["g0_column"],
            "allowance_equals_violation_E_reverse_T6": reach["allowance_equals_violation_at_E"]["reverse_T6"],
            "allowance_equals_violation_E_negative_g0_eighth": reach["allowance_equals_violation_at_E"]["negative_g0_eighth"],
            "cf5_source_over_g2_violation": one["cf5"]["S_nominal"] / (2 * 17 / 16384),
        },
        "controls_one_loop": {
            "reverse_T6": "INVALID_AT_FROZEN_E" if not reverse_ok else "VALID",
            "negative_g0_eighth": "VALID_ONLY_FOR_E_ABOVE_2.3e-4",
            "negative_g2_only": "INVALID_AT_FROZEN_E" if not g2_ok else "VALID",
        },
        "reach": {
            "min_excludable_g0_times_lambda_certified_single_row": floor,
            "min_excludable_g0_times_lambda_numerical_joint": lp["cf3_cf5_f2_g0_refined"]["N_min_per_unit_pairing_times_lambda"],
            "min_excludable_g2_times_lambda_numerical_joint": lp["cf3_cf5_f2_g2_refined"]["N_min_per_unit_pairing_times_lambda"],
            "shortfall_g0_eighth_certified": floor / (0.125 * lam),
            "shortfall_g0_eighth_numerical_joint": lp["cf3_cf5_f2_g0_refined"]["N_min_per_unit_pairing_times_lambda"] / (0.125 * lam),
            "every_control_closer_to_centre_than_T6": certs["symmetry_centre_distances"]["every_control_closer_than_T6"],
            "joint_lp_refinement_change": abs(lp["cf3_cf5_f2_g0_base"]["N_min_per_unit_pairing"]
                                              / lp["cf3_cf5_f2_g0_refined"]["N_min_per_unit_pairing"] - 1),
        },
        "certs_recheck": {
            "mismatches": len(certs["mismatches"]),
            "T6_ray_tight_continuum": certs["brackets"]["continuum"]["T6_ray_tight"],
            "T6_ray_tight_binned4": certs["brackets"]["4"]["T6_ray_tight"],
            "witnesses_below_cap": all(b["witness"]["below_cap"] for b in certs["brackets"].values()),
            "inner_continuum_moment": sup["inner_continuum_moment"],
            "numerical_support_times_lambda_beta64": sup["numerical_support_beta64"]["pos_times_lambda"],
            "numerical_support_times_lambda_beta128": sup["numerical_support"]["pos_times_lambda"],
        },
        "replay_21G": {
            "tree_byte_identical_after_regeneration": rep["tree_byte_identical_after_regeneration"],
            "pytest_passed": rep["pytest_passed"],
            "lean_theorems": rep["lean_theorems"],
            "lean_exit": rep["lean_exit"],
        },
        "audit_lean": {
            "theorems": len(lean["theorems"]),
            "mutations_rejected": sum(v["rejected"] for v in lean["mutations"].values()),
            "axioms_standard": lean["axioms_within_standard_set"],
        },
        "observable": {
            "LVK_quartic_threshold_GeV": obs["thresholds"]["LVK_quartic_threshold_GeV_unit_coefficient"],
            "log10_coefficient_needed_string_gap": obs["thresholds"]["log10_coefficient_needed_for_LVK_quartic_at_gap"]["illustrative_string"],
        },
        "remote_spend_usd": 0,
        "pushed": False,
        "pr_opened": False,
        "files_sha256": {f: sha256((ROOT / f).read_bytes()).hexdigest() for f in files},
    }


HANDOFF_FILES = sorted(HANDOFF["files_sha256"])
EXPECTED = None


def expected():
    global EXPECTED
    if EXPECTED is None:
        EXPECTED = expected_handoff()
    return EXPECTED


def mutate(v):
    if isinstance(v, bool):
        return not v
    if isinstance(v, int):
        return v + 1
    if isinstance(v, float):
        return v * 1.01 + 1e-30
    if isinstance(v, str):
        return v + "x"
    return "mutated"


LEAF_PATHS = [p for p, _ in leaves(HANDOFF)]


# ------------------------------------------------------------------ handoff tests

def test_handoff_matches_independent_expectation():
    assert compare(HANDOFF, expected()) == []


def test_handoff_files_list_is_complete():
    must = {"report.md", "findings.tsv", "decisions.tsv", "lean/X21G.lean", "lean/status.json",
            "results/certs.json", "results/reach.json", "results/one_loop.json", "results/support.json",
            "results/joint_lp.json", "results/observable.json", "results/residues.json",
            "results/gate.json", "results/replay.json"}
    assert set(HANDOFF_FILES) == must


@pytest.mark.parametrize("path", LEAF_PATHS, ids=lambda p: "/".join(map(str, p)))
def test_handoff_field_mutation_detected(path):
    bad = copy.deepcopy(HANDOFF)
    node = bad
    for k in path[:-1]:
        node = node[k]
    node[path[-1]] = mutate(node[path[-1]])
    errs = compare(bad, expected())
    assert path in errs or any(path[:len(e)] == e for e in errs)


@pytest.mark.parametrize("key", sorted(HANDOFF), ids=str)
def test_handoff_missing_key_detected(key):
    bad = copy.deepcopy(HANDOFF)
    del bad[key]
    assert compare(bad, expected()) == [()]


def test_handoff_extra_key_detected():
    bad = copy.deepcopy(HANDOFF)
    bad["unexpected"] = 1
    assert compare(bad, expected()) == [()]


# ------------------------------------------------------------------ headline numbers

def test_tree_residues_cancel_only_with_u_pole():
    res = rj("results/residues.json")
    for k in ("b3", "cf3", "cf4", "cf5", "cf7", "f2"):
        assert res[k]["sum"] == "0" and res[k]["s_channel_only"] != "0"
    assert res["b2"]["sum"] == "1/q" and res["b2"]["frozen_prose_sign_sum"] == "-1/q"
    assert all(v["b2_minus_q2_b3"] == "0" for v in res["class_V_row_identity"].values())


def test_one_loop_ir_coefficient_survives_and_matches_21g_interval():
    one = rj("results/one_loop.json")
    cont = rj("audited_inputs/certs/nominal.json")["continuum"]
    lo, hi = (float(Q(v)) for v in cont["target_source"])
    assert lo <= one["cf3"]["S_nominal"] <= hi
    assert abs(one["cf3"]["S_B_per_lambda"]) > 1 and one["cf3"]["quadrature_change"] < 1e-10
    assert abs(one["mpmath_cf3_nominal_per_lambda"] - one["cf3"]["S_nominal_per_lambda"]) < 1e-9
    g_lo, g_hi = (float(Q(v)) for v in cont["target_columns"][0])
    assert g_lo - 1e-12 <= one["g0_column"] <= g_hi + 1e-12


def test_certificates_exact_and_rays_one_integer_conservative():
    c = certs_x.run()
    assert c["mismatches"] == []
    for b in c["brackets"].values():
        assert b["T6_ray_inside_end_matches"] and b["T6_ray_outside_end_audited_minus_tight"] == 1
        w = b["witness"]
        assert w["moment_matches"] and w["weight_interval_matches"] and w["safe_cap_matches"]


def test_reflection_lemma_numerical_illustration():
    p = rj("results/support.json")["parseval_check"]
    assert abs(p["weighted_sum_all_J"]) < 1e-5 * p["weighted_abs_sum"]
    ns = rj("results/support.json")["numerical_support"]
    assert abs(ns["pos_times_lambda"] + ns["neg_times_lambda"]) < 1e-3 * ns["pos_times_lambda"]


def test_floors_exact():
    sup = rj("results/support.json")
    l2 = beta_l2()
    assert l2 == Q(3125, 546)
    c3 = Q(1, 6) + Q(3, 4) ** 5 / 3
    assert c3 == Q(755, 3072)
    assert math.isclose(sup["N_floor_S3Beta22_cf3_moment"], float(c3 * l2 / (PI_HI * LAM)), rel_tol=1e-15)
    assert math.isclose(sup["N_floor_any_weight_cf3_moment"], float(c3 * 4 / (PI_HI * LAM)), rel_tol=1e-15)
    inner = sup["inner_continuum_moment"][1]
    assert sup["N_floor_S3Beta22_cf3_moment"] < inner < float(Q(rj("audited_inputs/certs/nominal.json")["continuum"]["support_upper"]))


def test_controls_closer_than_t6_and_joint_lp_stable():
    reach = rj("results/reach.json")
    assert all(v["closer_than_T6"] for v in reach["S3Beta22_single_row"]["controls"].values())
    lp = rj("results/joint_lp.json")["results"]
    for k in ("cf3_only_g0", "cf3_cf5_f2_g0", "cf3_cf5_f2_g2"):
        a, b = lp[f"{k}_base"]["N_min_per_unit_pairing"], lp[f"{k}_refined"]["N_min_per_unit_pairing"]
        assert abs(a / b - 1) < 0.02 and "Optimal" in lp[f"{k}_refined"]["status"]
    assert lp["cf3_cf5_f2_g0_refined"]["N_min_per_unit_pairing"] > 1000 * 0.125


def test_t6_point_definition():
    assert certs_x.point("1000000_T6") == tuple(10**6 * c for c in T6)


# ------------------------------------------------------------------ Lean

def test_lean_compiles_clean_with_live_mutations():
    st = lean_x.run()
    assert st["exit_code"] == 0 and st["warnings"] == 0 and st["errors"] == 0
    assert not st["sorry_in_source"] and not st["native_decide_in_source"]
    assert st["every_theorem_has_axiom_report"] and st["axioms_within_standard_set"]
    assert len(st["mutations"]) >= 3 and st["all_mutations_rejected"]
    assert st == rj("lean/status.json")


# ------------------------------------------------------------------ provenance

def test_audited_inputs_byte_identical_to_git():
    rows = tsv("audited_inputs/MANIFEST.tsv")
    assert len(rows) == 10
    for r in rows:
        data = (ROOT / r["file"]).read_bytes()
        assert sha256(data).hexdigest() == r["sha256"]
        blob = subprocess.check_output(["git", "show", f"{r['commit']}:{r['path']}"], cwd=ROOT)
        assert blob == data


def test_replay_record():
    rep = rj("results/replay.json")
    assert rep["audited_commit"] == AUDITED
    assert rep["tree_byte_identical_after_regeneration"] and rep["pytest_passed"] == 59
    assert not rep["pytest_failed_or_skipped"] and rep["lean_exit"] == 0 and rep["lean_warnings"] == 0
    assert set(rep["lean_axioms"]) <= {"propext", "Classical.choice", "Quot.sound"}


def test_base_and_quarantine():
    for c in (BASE, AUDITED, GATE):
        subprocess.check_call(["git", "cat-file", "-e", c + "^{commit}"], cwd=ROOT)
    for q in ("c3c4dca", "a0a5f68", "417c8be"):
        r = subprocess.run(["git", "merge-base", "--is-ancestor", q, "HEAD"], cwd=ROOT,
                           capture_output=True)
        assert r.returncode != 0


# ------------------------------------------------------------------ tables and report

def test_tsv_tables_unique():
    for rel in ("findings.tsv", "decisions.tsv"):
        rows = tsv(rel)
        ids = [r["id"] for r in rows]
        assert len(ids) == len(set(ids))
        assert len({tuple(r.values()) for r in rows}) == len(rows)
    sev = {r["severity"] for r in tsv("findings.tsv")}
    assert sev <= {"CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"}


def test_report_structure_and_tally():
    text = (ROOT / "report.md").read_text()
    heads = [l for l in text.splitlines() if l.startswith("## ")]
    assert heads[-1] == "## Honest Open Limits"
    for word in ("TREE-ONLY", "NOT ACHIEVABLE", "VERIFIED_PASS", "CERTIFIED", "NUMERICAL", "ANALYTIC"):
        assert word in text
    t = HANDOFF["tally"]
    line = f"Tally: CRITICAL {t['CRITICAL']}, MAJOR {t['MAJOR']}, MINOR {t['MINOR']}, VERIFIED_PASS {t['VERIFIED_PASS']}, OPEN {t['OPEN']}."
    assert line in text
    for r in tsv("findings.tsv"):
        assert f"| {r['id']} | {r['severity']} |" in text


# ------------------------------------------------------------------ hygiene

def all_files():
    for dp, dn, fn in os.walk(ROOT):
        dn[:] = [d for d in dn if d != "__pycache__"]
        for f in fn:
            if not f.endswith(".pyc"):
                yield Path(dp) / f


def test_strict_json_everywhere():
    for p in all_files():
        if p.suffix == ".json":
            obj = strict_load(p)
            json.dumps(obj, allow_nan=False)


def test_generated_json_canonical():
    for rel in ("wave23_handoff.json", "lean/status.json", "results/certs.json", "results/reach.json",
                "results/observable.json", "results/gate.json", "results/replay.json"):
        obj = rj(rel)
        assert (ROOT / rel).read_text() == json.dumps(obj, indent=2, allow_nan=False, sort_keys=True) + "\n"


def test_banned_token_absent_in_names_bytes_identifiers():
    for p in all_files():
        assert TOKEN not in str(p.relative_to(ROOT)).lower()
        assert TOKEN.encode() not in p.read_bytes().lower()
        if p.suffix == ".py":
            for node in ast.walk(ast.parse(p.read_text())):
                for attr in ("id", "name", "attr", "arg"):
                    v = getattr(node, attr, None)
                    if isinstance(v, str):
                        assert TOKEN not in v.lower()


def test_banned_token_absent_in_commit_messages():
    log = subprocess.check_output(["git", "log", "--format=%B", f"{BASE}..HEAD", "--", "."], cwd=ROOT, text=True)
    assert TOKEN not in log.lower()


def test_no_control_bytes():
    for p in all_files():
        data = p.read_bytes()
        assert not any((b < 32 and b not in (9, 10)) or b == 127 for b in data), p
