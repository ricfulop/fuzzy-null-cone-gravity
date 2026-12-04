"""Audit X19B tests: hygiene, headline numbers, exact consistency, Lean, handoff, mutations.

Run from this folder:  pytest -p no:cacheprovider -W error -v
Only the standard library, pytest and this folder's pure-Python modules
(toricfan, make_handoff, leancheck) are imported; nothing needs Sage.
"""
import copy
import csv
import hashlib
import json
import os
import re
import subprocess
from fractions import Fraction
from math import prod
from pathlib import Path

import pytest

import leancheck
import make_handoff
from toricfan import ROW33, ROW38, ROW39, ROW43, ROW44, build_fan, fan_checks

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
FOLDER_REL = "exploratory/wave19_audit_x19b_p3_row33_marked_test"
MIRROR = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
              "wave19-audit-x19b-p3-row33-marked-test-2026-12-03")
BASE = make_handoff.BASE
QUARANTINE = ("c3c4dca", "a0a5f68", "417c8be")
BANNED = "".join(map(chr, (111, 114, 120)))
TEXT_SUFFIXES = {".md", ".py", ".json", ".tsv", ".lean", ".sh", ".log", ".txt"}
ROWS = {"1,3,7,3": ROW33, "3,1,5,1": ROW43, "1,2,5,3": ROW38, "2,1,5,2": ROW44, "3,1,5,2": ROW39}


# ---------------------------------------------------------------- fixtures
@pytest.fixture(scope="session", autouse=True)
def remove_bytecode_at_teardown():
    yield
    for p in sorted(HERE.rglob("*.pyc")):
        p.unlink()
    for d in sorted(HERE.rglob("__pycache__"), reverse=True):
        if d.is_dir() and not any(d.iterdir()):
            d.rmdir()


def load(name):
    return json.loads((HERE / name).read_text())


def strict_load(path):
    def bad(token):
        raise ValueError(f"non-RFC-8259 constant {token} in {path.name}")
    return json.loads(path.read_text(), parse_constant=bad)


def files():
    return sorted(p for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts)


def evaluate(terms, point):
    return sum(t[-1] * prod(x ** e for x, e in zip(point, t[:-1], strict=True)) for t in terms)


def F(s):
    return Fraction(s)


# ---------------------------------------------------------------- hygiene
def test_json_strict_everywhere():
    js = [p for p in files() if p.suffix == ".json"]
    assert len(js) >= 15
    for p in js:
        strict_load(p)


def test_banned_token_absent_in_files_names_and_commits():
    for p in files():
        assert BANNED not in p.name.lower()
        assert BANNED not in p.read_bytes().decode("utf-8", errors="replace").lower(), p.name
    log = subprocess.run(["git", "log", f"{BASE}..HEAD", "--format=%B"], cwd=REPO,
                         capture_output=True, text=True, check=True).stdout
    assert BANNED not in log.lower()


def test_no_control_characters_in_text_files():
    for p in files():
        if p.suffix in TEXT_SUFFIXES:
            text = p.read_text()
            assert not [c for c in text if ord(c) < 32 and c not in "\n\t"], p.name
            assert "\x7f" not in text, p.name


def test_decisions_tsv_unique_rows():
    rows = list(csv.reader((HERE / "decisions.tsv").read_text().splitlines(), delimiter="\t"))
    assert rows[0] == ["id", "topic", "decision", "reason"]
    body = rows[1:]
    assert len(body) >= 15
    assert all(len(r) == 4 for r in body)
    assert len({tuple(r) for r in body}) == len(body)
    assert len({r[0] for r in body}) == len(body)
    assert len({r[2] for r in body}) == len(body)


def test_report_structure_and_labels():
    text = (HERE / "report.md").read_text()
    heads = re.findall(r"^## (.+)$", text, re.M)
    assert heads[-1].strip() == "Honest Open Limits"
    for needed in ("Certified results", "Numerical results"):
        assert any(h.startswith(needed) for h in heads), needed
    for task in ("(a) Row 33", "(b) Row 43", "(c) Row 38", "(d) Severity"):
        assert task in text, task
    h = load("audit_handoff.json")
    for f in h["findings"]:
        m = re.search(rf"^### {f['id']} · (\w+)", text, re.M)
        assert m and m.group(1) == f["label"], f["id"]
    assert len(re.findall(r"^### A\d\d · ", text, re.M)) == len(h["findings"])
    for lab, n in h["severity_tally"].items():
        assert sum(1 for f in h["findings"] if f["label"] == lab) == n
    assert "\\cdot" in text and "\\mathbb" in text  # LaTeX backslashes survived


def test_git_ancestry_and_scope_of_changes():
    def anc(c):
        return subprocess.run(["git", "merge-base", "--is-ancestor", c, "HEAD"], cwd=REPO).returncode
    assert anc(BASE) == 0
    for c in QUARANTINE:
        assert anc(c) == 1, c
    changed = subprocess.run(["git", "status", "--porcelain", "--untracked-files=all"], cwd=REPO,
                             capture_output=True, text=True, check=True).stdout.splitlines()
    assert all(line[3:].startswith(FOLDER_REL + "/") for line in changed), changed
    diff = subprocess.run(["git", "diff", "--name-only", f"{BASE}..HEAD"], cwd=REPO,
                          capture_output=True, text=True, check=True).stdout.split()
    assert all(p.startswith(FOLDER_REL + "/") for p in diff), diff


def test_mirror_byte_identical():
    local = {p.relative_to(HERE) for p in files()}
    mirror = {p.relative_to(MIRROR) for p in MIRROR.rglob("*") if p.is_file()}
    assert local == mirror
    for rel in local:
        assert (HERE / rel).read_bytes() == (MIRROR / rel).read_bytes(), rel


def test_input_provenance_hashes():
    rows = list(csv.DictReader((HERE / "inputs/PROVENANCE.tsv").read_text().splitlines(), delimiter="\t"))
    assert len(rows) == 4
    names = {p.name for p in (HERE / "inputs").iterdir() if p.suffix == ".json"}
    assert names == {r["file"] for r in rows}
    for r in rows:
        assert hashlib.sha256((HERE / "inputs" / r["file"]).read_bytes()).hexdigest() == r["sha256"]
        assert r["source_commit"] in (make_handoff.AUDITED, "e83de7eb9d80682ff4da7e35b1b59bb8dee9227e")
    snap = load("x18b_fan_snapshot.json")
    assert "e83de7e" in snap["provenance"]


# ---------------------------------------------------------------- ambient
@pytest.mark.parametrize("key", sorted(ROWS))
def test_fan_equals_x18b_snapshot_and_is_smooth_complete(key):
    rays, cones = build_fan(ROWS[key])
    snap = load("x18b_fan_snapshot.json")["rows"][key]
    assert {k: list(v) for k, v in rays.items()} == snap["rays"]
    assert sorted(map(tuple, map(sorted, snap["cones"]))) == cones
    chk = fan_checks(rays, cones)
    assert chk["unimodular"] and chk["pure"] and chk["every_facet_in_two_cones"]


def good_charts(row):
    rays, cones = build_fan(row)
    comp = {"z", "v"} if row[1] != 1 else {"z"}
    good = [c for c in cones if comp.isdisjoint(c)]
    covered = all(any(set(c) - comp <= set(g) for g in good) for c in cones)
    return good, cones, covered


CERTS = {"witness33": (ROW33, "inputs/witness33_19b.json"),
         "second_witness33": (ROW33, "second_witness33.json"),
         "reference33": (ROW33, "inputs/reference33_x18b_trial33.json"),
         "row43_tuned": (ROW43, "inputs/row43_tuned_19b.json"),
         "row43_reference": (ROW43, "inputs/row43_reference_19b.json"),
         "row38_tuned": (ROW38, "row38_tuned.json")}


@pytest.mark.parametrize("name", sorted(CERTS))
def test_smoothness_certificates_cover_every_chart(name):
    row, member = CERTS[name]
    cert = load(f"certs/{name}_smooth_p32003.json")
    good, cones, covered = good_charts(row)
    assert covered and cert["cover_ok"]
    assert cert["prime"] == 32003 and cert["member_file"] == member
    assert cert["all_maximal_cones"] == len(cones)
    assert cert["charts_checked"] == cert["charts_unit"] == len(good)
    assert sorted(tuple(sorted(c["cone"])) for c in cert["charts"]) == sorted(good)
    assert all(c["unit_ideal"] for c in cert["charts"])
    assert cert["d8_nonzero"] and cert["degrees_ok"]


# ---------------------------------------------------------------- members (exact integers)
def test_witness_member_tuning_and_family():
    wit = load("inputs/witness33_19b.json")
    ref = load("inputs/reference33_x18b_trial33.json")
    p = (0, 0, 1, -1)
    assert wit["W2"] == ref["W2"] and wit["W3"] == ref["W3"]
    vals = {"W2": evaluate(wit["W2"], p), "W3": evaluate(wit["W3"], p),
            "d6": evaluate(wit["coefficients"]["6"], p), "d7": evaluate(wit["coefficients"]["7"], p)}
    assert vals == {"W2": 0, "W3": 0, "d6": 0, "d7": 0}
    assert evaluate(ref["coefficients"]["6"], p) == 29 and evaluate(ref["coefficients"]["7"], p) == 0
    assert wit["coefficients"]["8"] == [[0, 0, 0, 0, 15]] and ref["coefficients"]["8"] == [[0, 0, 0, 0, 1]]
    g = load("witness_geometry.json")
    assert g["witness_values_at_point"] == vals and g["det_dW3_dd6_dd7_chart"] == 6051


def test_second_witness_differs_only_in_needed_coefficients():
    sw = load("second_witness33.json")
    ref = load("inputs/reference33_x18b_trial33.json")
    p2 = (1, -1, 0, 0)
    needed = load("witness_geometry.json")["second_witness"]["needed"]
    assert needed == [6, 7, 9, 10]
    assert sw["W2"] == ref["W2"] and sw["W3"] == ref["W3"] and sw["seed"] == 1931
    for k in ref["coefficients"]:
        if int(k) in needed:
            assert evaluate(sw["coefficients"][k], p2) == 0
            assert sw["coefficients"][k] != ref["coefficients"][k]
        else:
            assert sw["coefficients"][k] == ref["coefficients"][k]
    assert evaluate(sw["W2"], p2) == 0 and evaluate(sw["W3"], p2) == 0


def test_row38_member_tuning():
    m = load("row38_tuned.json")
    p = (0, 0, 1, -1)
    assert m["seed"] == 38019 and m["row"] == [1, 2, 5, 3]
    assert evaluate(m["W2"], p) == 0 and evaluate(m["W3"], p) == 0
    assert all(sum(t[:4]) == 2 for t in m["W3"])
    for k in ("6", "7"):
        assert evaluate(m["coefficients"][k], p) == 0
    assert load("row38_geometry.json")["needed"] == [6, 7]


def test_row43_member_tuning_and_line():
    t = load("inputs/row43_tuned_19b.json")
    r = load("inputs/row43_reference_19b.json")
    pp = (0, 0, 0, 1)  # (w, a, b, c)
    assert evaluate(t["W2"], pp) == 0
    assert evaluate(t["coefficients"]["6"], pp) == 0 and evaluate(t["coefficients"]["7"], pp) == 0
    line = [[1, 2, -1, 1], [0, 1, 1, -2]]
    assert t["line"] == r["line"] == line
    assert [sum(a * b for a, b in zip(L, pp)) for L in line] == [1, -2]  # p' is off the line
    # two points spanning the line (kernel vectors of the 2x4 matrix), exact
    pts = [(3, -1, 1, 0), (-5, 2, 0, 1)]
    for q in pts:
        assert all(sum(a * b for a, b in zip(L, q)) == 0 for L in line)
    for member in (t, r):
        for terms in (member["W2"], member["coefficients"]["1"], member["coefficients"]["5"]):
            # a form vanishes on the line iff it vanishes at deg+1 distinct points of it
            deg = sum(terms[0][:4])
            for s in range(deg + 1):
                q = tuple(pts[0][i] + s * pts[1][i] for i in range(4))
                assert evaluate(terms, q) == 0


# ---------------------------------------------------------------- headline numbers
def test_row33_headlines():
    r = load("row33_intersections.json")
    assert (r["chi"], r["G_squared"], r["N_D3"]) == ("864", "6", "33")
    assert r["rank_L_gram"] == r["rank_conditions"] == r["rank_upper_bound_relations"] == 10
    assert r["smith"] == [1, 1, 1, 1, 1, 3, 3, 3, 48, 144] and r["discriminant"] == 186624
    assert r["x_order_mod_L"] == 4
    assert (r["x_square"], r["c2_square"], r["x_c2"]) == ("192", "768", "378")
    assert r["six_family_order_mod_L"] == 1 and r["six_family_N_D3"] == "24"
    assert r["published_residual_1p_equals_solved"] and not r["published_literal_1p_equals_solved"]
    assert r["onep_residual_minus_literal_equals_kH2_in_L"] == [3]
    assert r["solution_independent_of_2_1_reading"] and r["all_cones_degree_one"]
    assert r["c1_restricts_to_zero"]
    assert F(r["chi"]) / 24 - F(r["G_squared"]) / 2 == F(r["N_D3"])


def test_witness_headlines_three_routes():
    r = load("row33_intersections.json")
    s = r["point_fibre_surfaces"]["e1,f1"]
    assert s["G_groebner"] == s["G_toric_restriction"] == s["G_published_groebner"] == "1/4"
    assert s["c2_groebner"] == s["c2_toric_restriction"] == s["c2_normal_bundle"] == "-1"
    assert s["star_cycle"] == ["e0", "f0", "f2", "y"]
    w = r["witness_surface"]
    assert (w["G"], w["c2"], w["x"], w["four_x"], w["marked_residue_mod4"]) == ("1/4", "-1", "-1/4", "-1", 3)
    assert (w["S_dot_S"], w["euler_S"], w["wu_parity_ok"]) == ("3", "4", True)
    assert w["class"] == "H^3 E1 F1"
    g = load("witness_geometry.json")
    assert len(g["witness_surface_charts"]) == 8 and not g["reference_contains_witness_surface"]


def test_second_witness_headlines():
    s = load("row33_intersections.json")["point_fibre_surfaces"]["e0,f1"]
    assert (s["G_groebner"], s["c2_groebner"], s["c2_normal_bundle"], s["x"]) == ("-1/4", "1", "1", "1/4")
    assert s["needed_d"] == [6, 7, 9, 10] and s["realizable_with_d8_nonzero"]
    sw = load("witness_geometry.json")["second_witness"]
    assert sw["pair"] == ["e0", "f1"] and sw["point"] == [1, -1, 0, 0] and len(sw["surface_charts"]) == 8


def test_row43_headlines():
    r = load("row43_candidate.json")
    assert (r["chi"], r["G_squared"], r["N_D3"]) == ("1056", "2", "43")
    assert r["rank_L_gram"] == r["rank_upper_bound_relations"] == 10
    assert r["smith"] == [1, 1, 1, 1, 1, 1, 3, 3, 144, 144] and r["x_order_mod_L"] == 12
    assert r["corrected_vector_equals_solved"] and not r["printed_vector_equals_solved"]
    S = r["S43"]
    assert (S["S_dot_S"], S["charge_q"], S["pi_L_S_square"], S["G"], S["c2"], S["x"]) == \
        ("10", "-1", "2/9", "2/3", "6", "11/3")
    assert (r["U_square"], r["Gprime_square"], r["N_D3_prime"]) == ("82/9", "84", "2")
    assert (r["x_prime_dot_S"], r["G_prime_dot_S"], r["T_H_square"]) == ("31", "28", "-6")
    Z = r["Z"]
    assert (Z["G_groebner"], Z["c2_groebner"], Z["c2_normal_bundle"]) == ("1/4", "-1", "-1")
    assert (Z["piS_groebner"], Z["E1H_groebner"], Z["x_prime"], Z["four_x_prime"]) == ("0", "0", "-1/4", "-1")
    assert Z["marked_residue_mod4"] == 3 and r["vertical_part_order_mod_L"] == 4
    assert len(r["Z_charts"]) == 4 and len(r["S43_charts_in_tuned"]) == 8 and r["same_line"]


def test_row43_candidate_arithmetic():
    r = load("row43_candidate.json")
    S, q = r["S43"], F(r["S43"]["charge_q"])
    U2 = F(S["S_dot_S"]) - F(S["pi_L_S_square"]) - Fraction(2, 3) * q * q
    assert U2 == F(r["U_square"]) == Fraction(82, 9)
    assert F(r["G_squared"]) + 9 * U2 == F(r["Gprime_square"])  # G.U = 0
    assert F(r["chi"]) / 24 - F(r["Gprime_square"]) / 2 == F(r["N_D3_prime"]) == 2
    assert F(S["x"]) + 3 * F(r["U_dot_S"]) == F(r["x_prime_dot_S"])
    Z = r["Z"]
    xz = F(Z["G_groebner"]) + F(Z["c2_groebner"]) / 2
    assert xz - 3 * F(Z["piS_groebner"]) + F(Z["E1H_groebner"]) / 2 == F(Z["x_prime"])
    assert 4 * F(Z["x_prime"]) == F(Z["four_x_prime"]) and int(F(Z["four_x_prime"])) % 4 == 3


def test_row38_headlines():
    g = load("row38_geometry.json")
    assert (g["x"], g["mark"]["G"], g["mark"]["c2"]) == ("-1/8", "3/8", "-1")
    assert g["values_at_point"] == {"W2": 0, "W3": 0, "d6": 0, "d7": 0}
    assert len(g["surface_charts"]) == 8 and not g["x_integral"]


def test_scope_rows_headlines():
    s = load("scope_rows.json")
    want = {"1,3,7,3": ("33", "-1/4", [3]), "3,1,5,1": ("43", "-1/4", [3]), "1,2,5,3": ("38", "-1/8", [3]),
            "2,1,5,2": ("44", "-1/8", [4]), "3,1,5,2": ("39", "-1/4", [6])}
    for key, (nd3, xe1f1, k) in want.items():
        r = s[key]
        assert r["N_D3"] == nd3 and r["point_fibre_surfaces"]["e1,f1"]["x"] == xe1f1
        assert r["rank_L_gram"] == r["rank_conditions"] == r["rank_upper_bound_relations"]
        assert r["table_vector_equals_solved"] and not r["table_vector_equals_solved_with_literal_1p"]
        assert r["chiral_indices"] == {"2_1": "-3", "2_2": "0", "3_1": "3", "3_2": "0", "3_3": "3",
                                       "3_4": "0", "32": "-3", "1p": "0", "1m": "3"}
        assert r["onep_residual_minus_literal_equals_kH2_in_L"] == k


def test_every_surface_record_is_arithmetically_consistent():
    """x = G + c2/2, Wu parity S.S = c2.S mod 2, on every recorded surface in every row."""
    n = 0
    for key, r in load("scope_rows.json").items():
        for name, v in r["point_fibre_surfaces"].items():
            if v.get("x") is None:
                continue
            x = F(v["G"]) + F(v["c2"]) / 2
            assert x == F(v["x"]) and v["x_integral"] == (x.denominator == 1), (key, name)
            assert (F(v["S_dot_S"]) - F(v["c2"])) % 2 == 0 and v["wu_parity_ok"]
            n += 1
    for name, v in load("row33_intersections.json")["point_fibre_surfaces"].items():
        if v.get("cone"):
            x = F(v["G_groebner"]) + F(v["c2_groebner"]) / 2
            assert x == F(v["x"]) and 4 * x == F(v["four_x"])
            if v["realizable_with_d8_nonzero"]:
                assert v["published_equals_solved_on_surface"]
            n += 1
    assert n >= 30


def test_controls_class_marks_match_19B():
    c = load("controls33.json")
    for k, v in c["class_marks"].items():
        assert F(v["G"]) + F(v["c2"]) / 2 == F(v["x"])
        assert F(v["x"]).denominator == 1, k
    for k, v in make_handoff.CLAIMS_19B["controls"].items():
        assert c["class_marks"][k]["x"] == v, k
    sb = c["split_base_reference"]
    assert sb["line_in_W3_and_g"] and sb["saturation_exponent"] == 1
    assert sb["residual_smooth"] and sb["no_d6_d7_zero_on_W2_W3"]


# ---------------------------------------------------------------- replay of 19B
def test_replay_of_19B():
    for name in ("replay19b.json", "replay19b_full.json"):
        r = load(name)
        assert r["head"] == make_handoff.AUDITED and r["status_clean"] and r["base_is_ancestor"]
        assert all(r["quarantine_not_ancestor"].values())
        assert r["file_count"] == 31 and r["mirror_byte_identical"]
        assert r["control_character_files"] == [] and r["banned_token_files"] == []
        assert not r["banned_token_in_commit_message"]
        p = r["pytest"]
        assert (p["passed"], p["failed"], p["skipped"], p["errors"], p["warnings"]) == (10, 0, 0, 0, 0)
        assert len(p["test_ids"]) == 10
        lean = r["lean"]
        assert "error" not in lean
        assert r["reproduce_light"]["returncode"] == 0 and r["reproduce_light_changed_files"] == []
        assert len(r["mutations"]) == 6 and r["all_mutations_caught"]
        assert all(m["failed_tests"] >= 1 for m in r["mutations"])
        assert r["clone_clean_after"] == []
    full = load("replay19b_full.json")
    assert full["reproduce_full"]["returncode"] == 0 and full["reproduce_full_changed_files"] == []


# ---------------------------------------------------------------- Lean
def test_lean_live_compile_and_mutations():
    rep = leancheck.lean_report()
    assert rep["compiles"] and rep["warnings"] == 0 and rep["errors"] == 0
    assert rep["sorry"] == 0 and not rep["native_decide"] and rep["imports"] == ["Init"]
    assert rep["axioms_allowed"] and set(rep["axioms_used"]) <= leancheck.ALLOWED_AXIOMS
    assert rep["theorem_count"] == 13
    assert rep["mutations_rejected"] == len(rep["mutations"]) >= 3
    stored = load("lean_check.json")
    for k in ("compiles", "warnings", "sorry", "theorems", "axioms_by_theorem", "mutations_rejected"):
        assert stored[k] == rep[k], k


# ---------------------------------------------------------------- handoff consistency
def leaves(obj, path=()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from leaves(v, path + (k,))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from leaves(v, path + (i,))
    else:
        yield path, obj


def mismatches(a, b, path=()):
    if type(a) is not type(b):
        return [path]
    if isinstance(a, dict):
        if set(a) != set(b):
            return [path]
        return [m for k in a for m in mismatches(a[k], b[k], path + (k,))]
    if isinstance(a, list):
        if len(a) != len(b):
            return [path]
        return [m for i in range(len(a)) for m in mismatches(a[i], b[i], path + (i,))]
    return [] if a == b else [path]


def altered(v):
    if isinstance(v, bool):
        return not v
    if isinstance(v, int):
        return v + 1
    if v is None:
        return 0
    return str(v) + "x"


def test_handoff_rebuilds_exactly():
    assert mismatches(make_handoff.build(), load("audit_handoff.json")) == []


def test_handoff_every_serialized_leaf_is_guarded():
    built = make_handoff.build()
    stored = load("audit_handoff.json")
    paths = [p for p, _ in leaves(stored)]
    assert len(paths) >= 300
    for path, value in leaves(stored):
        mutated = copy.deepcopy(stored)
        cur = mutated
        for k in path[:-1]:
            cur = cur[k]
        cur[path[-1]] = altered(value)
        assert mismatches(built, mutated) == [path], path


def test_handoff_verdicts_and_tally():
    h = load("audit_handoff.json")
    assert h["verdicts"]["row33"] == "OBSTRUCTED CONFIRMED"
    assert h["verdicts"]["row43_a3"] == "OBSTRUCTED CONFIRMED"
    assert h["verdicts"]["row38"] == "OBSTRUCTED (decided by this audit)"
    assert h["transport_hypotheses_met"] and all(h["agreement_with_19B"].values())
    assert h["severity_tally"] == {"CRITICAL": 0, "MAJOR": 0, "MINOR": 2, "VERIFIED_PASS": 8, "OPEN": 1}
    assert h["remote_spend_usd"] == 0 and h["pushed"] is False and h["pull_request"] is False


# ---------------------------------------------------------------- mutation tests
def test_mutation_of_member_coefficient_is_caught():
    """Changing one coefficient of d6 in the witness member breaks the tuning check."""
    wit = load("inputs/witness33_19b.json")
    p = (0, 0, 1, -1)
    assert evaluate(wit["coefficients"]["6"], p) == 0
    bad = copy.deepcopy(wit)
    t = next(t for t in bad["coefficients"]["6"] if t[0] == t[1] == 0)  # a monomial in c, d only
    t[-1] += 1
    assert evaluate(bad["coefficients"]["6"], p) != 0


@pytest.mark.parametrize("field,new", [("G_groebner", "1/2"), ("c2_groebner", "1"), ("x", "-1/2")])
def test_mutation_of_witness_pairing_is_caught(field, new):
    r = load("row33_intersections.json")
    s = copy.deepcopy(r["point_fibre_surfaces"]["e1,f1"])
    s[field] = new
    consistent = F(s["G_groebner"]) + F(s["c2_groebner"]) / 2 == F(s["x"])
    three_routes = s["G_groebner"] == s["G_toric_restriction"] and s["c2_groebner"] == s["c2_normal_bundle"]
    assert not (consistent and three_routes)


def test_mutation_of_row43_pairing_is_caught():
    r = load("row43_candidate.json")
    Z = copy.deepcopy(r["Z"])
    Z["x_prime"] = "1/4"
    xz = F(Z["G_groebner"]) + F(Z["c2_groebner"]) / 2
    assert xz - 3 * F(Z["piS_groebner"]) + F(Z["E1H_groebner"]) / 2 != F(Z["x_prime"])
