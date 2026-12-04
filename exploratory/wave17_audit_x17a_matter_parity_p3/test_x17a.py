"""Audit X17A test suite: hygiene, headline numbers, handoff consistency, mutations, Lean.

Run: OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 \
     ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 python3 -m pytest -p no:cacheprovider -W error -v
Pure Python (Sage-produced inputs are read as JSON and recomputed exactly).
"""
import json
import os
import subprocess
from fractions import Fraction as Fr
from pathlib import Path

import pytest

import flop_circuits
import gen_lean
import verify

HERE = Path(__file__).resolve().parent
BASE_SHA = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
QUARANTINE = ("c3c4dca", "a0a5f68", "417c8be")
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
BANNED = bytes([111, 114, 120])
TEXT_SUFFIXES = {".py", ".md", ".json", ".tsv", ".lean", ".txt"}


@pytest.fixture(scope="session", autouse=True)
def cleanup_bytecode():
    yield
    for p in HERE.rglob("*.pyc"):
        p.unlink()
    for p in sorted(HERE.rglob("__pycache__"), key=lambda q: -len(q.parts)):
        p.rmdir()


@pytest.fixture(scope="session")
def payload():
    return json.loads(json.dumps(verify.build(), sort_keys=True, allow_nan=False))


def git(*args):
    return subprocess.run(["git", *args], cwd=HERE, capture_output=True, text=True)


# ---------------------------------------------------------------- hygiene

def test_environment_caps():
    caps = dict(OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2",
                TORCH_NUM_THREADS="4", ELAN_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1")
    for k, v in caps.items():
        assert os.environ.get(k) == v, k


def test_banned_token_control_chars_and_strict_json():
    for p in HERE.rglob("*"):
        assert BANNED not in p.name.lower().encode(), p
        if not p.is_file() or "__pycache__" in p.parts:
            continue
        data = p.read_bytes()
        assert BANNED not in data.lower(), p
        if p.suffix in TEXT_SUFFIXES:
            assert not [c for c in data if c < 32 and c not in (9, 10)], p
        if p.suffix == ".json":
            verify.load(str(p.relative_to(HERE)))


def test_ancestry_and_scope():
    assert git("merge-base", "--is-ancestor", BASE_SHA, "HEAD").returncode == 0
    for c in QUARANTINE:
        assert git("merge-base", "--is-ancestor", c, "HEAD").returncode == 1, c
    root = Path(git("rev-parse", "--show-toplevel").stdout.strip())
    rel = str(HERE.relative_to(root)) + "/"
    changed = git("diff", "--name-only", BASE_SHA, "HEAD").stdout.split()
    assert all(p.startswith(rel) for p in changed), changed
    forbidden = ("paper1/", "paper2/", "paper3_su3_kms/", "paper4_4d_graviton_bootstrap/")
    assert not any(p.startswith(forbidden) for p in changed)


def test_decisions_and_report_structure():
    rows = (HERE / "decisions.tsv").read_text().splitlines()
    assert len(rows) == len(set(rows)) and len(rows) >= 5
    assert all(len(r.split("\t")) == 3 for r in rows)
    report = (HERE / "report.md").read_text()
    for label in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"):
        assert label in report
    assert report.rfind("\n## ") == report.index("\n## Honest Open Limits")
    assert "certified" in report.lower() and "numerical" in report.lower()


# ---------------------------------------------------------------- headline C1

def test_c1_headline(payload):
    c = payload["C1"]
    assert c["verdict"] == "CONFIRMED"
    assert (c["G_C"], c["c2_C"], c["x_C"], c["C_C"]) == ("0", "1", "1/2", "5")
    assert (c["C_vert_squared"], c["C_perp_squared"]) == ("-1/2", "11/2")
    assert (c["chi_top_C"], c["K_C_squared"], c["adjunction_holds"]) == ("4", "8", True)
    assert (c["x_squared"], c["x_order_mod_L"], c["chi"], c["N_D3"], c["G_squared"]) == (
        "207", 24, 1086, "44", "5/2")
    assert c["smith"] == [1, 1, 1, 1, 1, 1, 2, 2, 2, 288, 288]
    assert c["discriminant"] == 663552
    assert c["every_family_number_obstructed"] is True


def test_chart_certificate(payload):
    c = payload["C1"]
    assert (c["charts_total"], c["charts_meeting_C"]) == (39, 11)
    assert c["charts_all_pass"] is True and c["tuned_identities"] is True
    charts = verify.load("c_charts.json")
    for ch in charts["charts"]:
        if ch["meets_C"]:
            assert ch["dimension"] == 2 and ch["prime"] and ch["C_smooth"] and ch["Y_smooth_along_C"]
            if "f1" in ch["curves"]:
                assert ch["curves"]["f1"]["components"] == 1


def test_smoothness_subset(payload):
    c = payload["C1"]
    assert c["smooth_subset_prime"] == 65521
    assert c["smooth_subset_charts"] == 39 and c["smooth_subset_all_unit"] is True


def test_flux_reproduction_all_rows(payload):
    for key, r in payload["rows"].items():
        assert r["transversal"] and r["indices_hit_target"], key
        assert r["x_pairs_integrally_on_L"] and r["c2_even_on_L"] and r["L_even"], key
        assert Fr(r["N_D3"]) == verify.load("lattice_data.json")[key]["N_D3_paper"], key
        for name in ("C", "C_y"):
            assert r["surfaces"][name]["G_C"] == "0" and r["surfaces"][name]["wu_parity_holds"]
        assert r["surfaces"]["C"]["adjunction"]["holds"] and r["parity_formula_s7_s9_plus_n3"]


def test_row_split(payload):
    assert payload["obstructed_rows"] == ["2,1,5,2", "3,1,5,2", "1,2,5,3"]
    assert payload["surviving_rows"] == ["1,3,7,3", "3,1,5,1"]
    for key in payload["obstructed_rows"]:
        assert payload["rows"][key]["x_in_L_plus_graph_verticals"] is False
    for key in payload["surviving_rows"]:
        assert payload["rows"][key]["x_order_mod_L"] > 1


def test_remainder_rcperp_no_go(payload):
    assert payload["remainder_rC_perp_solutions"] == []


def test_m2_primitivity(payload):
    m2 = payload["rows"]["2,1,5,2"]["M2"]
    assert m2["proportional"] is True and Fr(m2["factor"]) != 0
    assert [Fr(v) for v in m2["ruling_degree_row"]] == [0, -1, 0, 0, 0, 1]


def test_v5_charges_and_roots(payload):
    for key, r in payload["rows"].items():
        rd = r["root_data"]
        assert rd["cartan_matrix_F1_F2_E1"] == [["2", "-1", "0"], ["-1", "2", "0"], ["0", "0", "2"]], key
        assert rd["x_dot_roots"] == ["1", "0", "0"] and rd["z2_root_invariant_shifts"] == [[0, 1, 0], [0, 1, 1]], key
        for m, v in r["matter_charges"].items():
            assert v["Z2_matches_print"] and v["U1_matches_print_up_to_conjugation"], (key, m)
    odd = sorted(m for m, v in payload["rows"]["2,1,5,2"]["matter_charges"].items() if v["Z2_odd"])
    assert odd == ["1m", "2_1", "32", "3_1", "3_3"]
    degs = {m: v["base_degree"] for m, v in payload["rows"]["2,1,5,2"]["matter_charges"].items()}
    assert degs == {"32": "2", "3_1": "3", "3_2": "6", "3_3": "11", "3_4": "9", "2_1": "22",
                    "2_2": "28", "1m": "49", "1p": "59"}


def test_family_lines_and_m2_factor(payload):
    orders = lambda k: [payload["rows"][k]["family_line"][str(n)]["order_mod_L"] for n in range(1, 7)]
    assert orders("3,1,5,1") == [36, 9, 12, 18, 36, 3]
    assert orders("1,3,7,3") == [12, 3, 4, 6, 12, 1]
    assert payload["rows"]["1,3,7,3"]["family_line"]["6"]["N_D3"] == "24"
    assert [payload["rows"][k]["x_order_mod_L"] for k in verify.ROW_KEYS] == [24, 24, 24, 4, 12]
    assert [(payload["rows"][k]["surfaces"]["C"]["C_vert_order_mod_L"],
             payload["rows"][k]["surfaces"]["C_y"]["C_vert_order_mod_L"])
            for k in ("2,1,5,2", "3,1,5,2", "1,2,5,3")] == [(4, 8), (4, 4), (6, 3)]
    m2 = payload["rows"]["2,1,5,2"]["M2"]
    assert m2["factor"] == "-3" and m2["G_t_D"] == ["0", "3", "0", "0", "0", "-3"]


def test_row39_instance(payload):
    r = payload["row39_instance"]
    assert r["row"] == [3, 1, 5, 2] and r["c_ray"] == [-1, -1, -1, -3, 2, -1] and r["n_cones"] == 67
    assert r["covering_counts"] == [1]
    assert r["homogeneity"]["Q_homogeneous"] and r["homogeneity"]["P_homogeneous"]
    assert r["tuning"] == {"d9_tuned": True, "d10_tuned": True}
    assert (r["C_charts"]["n"], r["C_charts"]["meeting"], r["C_charts"]["all_pass"]) == (39, 11, True)
    assert r["C_charts"]["f1_curve_components"] == [1]
    assert r["smooth_65521"] == {"n": 39, "all_unit": True}
    assert payload["row44_tuning_pure_python"] == {"d9_tuned": True, "d10_tuned": True}


def test_twisted_ambients(payload):
    ta = payload["twisted_ambients"]
    assert ta["row44_ray_equals_17A"] is True
    rays = {k: v["c_ray"] for k, v in ta["rows"].items()}
    assert rays == {"2,1,5,2": [-1, -1, -1, -2, 2, -1], "3,1,5,2": [-1, -1, -1, -3, 2, -1],
                    "3,1,5,1": [-1, -1, -1, -3, 3, -1]}
    sr44 = sorted(ta["rows"]["2,1,5,2"]["sr"])
    assert sr44 == sorted(["abcf0", "abcf1", "abcf2", "e0f2", "e0t", "e0z", "e1x", "e1z", "f0y",
                           "f1s", "f1t", "f2s", "f2x", "sy", "tx"])
    for key, r in ta["rows"].items():
        assert r["n_cones"] == 67 and r["covering_counts"] == [1], key
        assert r["homogeneity"]["Q_homogeneous"] and r["homogeneity"]["P_homogeneous"], key
        assert r["sr"] == ta["rows"]["2,1,5,2"]["sr"], key
    neg = ta["negative_control_17A_ray_on_row39"]
    assert neg["Q_homogeneous"] is False and neg["P_homogeneous"] is False
    assert payload["row39_instance"]["c_ray"] == rays["3,1,5,2"]


def test_six_d_cross_check(payload):
    sd = payload["six_d_cross_check"]
    assert sorted(sd) == ["2,1,5,2", "3,1,5,1", "3,1,5,2"]
    expected = {"2,1,5,2": ("1086", "1", "5"), "3,1,5,2": ("966", "1", "5"), "3,1,5,1": ("1056", "-4", "0")}
    for key, (chi, c2c, cc) in expected.items():
        r = sd[key]
        assert (r["chi_Y_6d"], r["c2_C_6d"], r["C_C_6d"]) == (chi, c2c, cc), key
        assert (r["chi_top_C_6d"], r["K2_6d"]) == ("4", "8"), key
        assert r["g_homogeneous"] and r["adjunction_6d"] and r["agrees_with_7d"], key
    raw = verify.load("six_d_pairings.json")
    assert raw["2,1,5,2"]["c2_squared"] == "842"
    for key, r in raw.items():  # Todd: chi(O_Y) = (3 c2^2 - c4) / 720 = 2 on a CY fourfold
        assert 3 * int(r["c2_squared"]) - int(r["chi_Y"]) == 1440, key


def test_tuning_mutation_detected():
    h = verify.load("inputs/p3_geometry_handoff_17A.json")
    coeffs = json.loads(json.dumps(h["ambient"]["coefficients"]))
    coeffs["10"][0][4] += 1
    assert verify.tuning_identities(coeffs, h["obstruction"]) == {"d9_tuned": True, "d10_tuned": False}


def test_toric_phases(payload):
    fresh = json.loads((HERE / "flop_circuits.json").read_text())
    flop_circuits.main()
    assert json.loads((HERE / "flop_circuits.json").read_text()) == fresh
    assert fresh["n_fibration_preserving_two_sided"] == 6
    assert fresh["all_fibration_preserving_sides_avoid_C"] is True
    assert payload["toric_phases"]["fibration_preserving_flips_avoid_C"] is True


def test_seventeen_a_rerun_record():
    r = verify.load("rerun_17a.json")
    assert r["commit"] == "25897e0b2ca6445727f8b26c80a321ac2c5ed3f4"
    assert r["baseline"]["returncode"] == 0 and r["baseline"]["counts"].get("failed", 0) == 0
    assert r["baseline"]["counts"].get("skipped", 0) == 0
    assert len(r["mutations"]) >= 3 and all(m["caught"] for m in r["mutations"])
    paths = [tuple(m["path"]) for m in r["mutations"]]
    assert ("obstruction", "c2_pairing") in paths
    assert any(p[:2] == ("ambient", "coefficients") for p in paths)
    assert r["checkout_clean_after"] is True


# ---------------------------------------------------------------- handoff consistency

def test_handoff_matches_recomputation(payload):
    stored = verify.load("x17a_audit_handoff.json")
    assert json.dumps(stored, sort_keys=True) == json.dumps(payload, sort_keys=True)


def leaf_paths(node, prefix=()):
    if isinstance(node, dict):
        for k, v in node.items():
            yield from leaf_paths(v, prefix + (k,))
    elif isinstance(node, list) and node and isinstance(node[0], (dict, list)):
        for i, v in enumerate(node):
            yield from leaf_paths(v, prefix + (i,))
    else:
        yield prefix


def test_every_handoff_field_is_checked(payload):
    """Mutating any single serialized leaf breaks the consistency comparison."""
    stored = verify.load("x17a_audit_handoff.json")
    paths = list(leaf_paths(stored))
    assert len(paths) > 100
    for path in paths:
        m = json.loads(json.dumps(stored))
        node = m
        for k in path[:-1]:
            node = node[k]
        node[path[-1]] = "__mutation__"
        assert json.dumps(m, sort_keys=True) != json.dumps(payload, sort_keys=True), path


def test_mutated_inputs_are_detected(tmp_path, monkeypatch):
    """Corrupting the C pairing, the c2 representative or a chart flag changes the verdict."""
    lat = verify.load("lattice_data.json")
    base = verify.analyse_row("2,1,5,2", lat, verify.load("surface_invariants.json"))
    m = json.loads(json.dumps(lat))
    m["2,1,5,2"]["surfaces"]["C"]["self_intersection"] = "6"
    r = verify.analyse_row("2,1,5,2", m, verify.load("surface_invariants.json"))
    assert r["surfaces"]["C"]["wu_parity_holds"] is False
    m = json.loads(json.dumps(lat))
    m["2,1,5,2"]["surfaces"]["C"]["pairings"][0] = "2"
    with pytest.raises(AssertionError):
        verify.analyse_row("2,1,5,2", m, verify.load("surface_invariants.json"))
    m = json.loads(json.dumps(lat))
    m["2,1,5,2"]["coef_c2"] = [str(Fr(s) * 3) for s in m["2,1,5,2"]["coef_c2"]]
    with pytest.raises(AssertionError):
        verify.analyse_row("2,1,5,2", m, verify.load("surface_invariants.json"))
    assert base["surfaces"]["C"]["x_C"] == "1/2"


def test_smith_and_order_engine_mutation():
    lat = verify.load("lattice_data.json")["2,1,5,2"]
    gram = [list(r) for r in lat["gram"]]
    assert verify.smith_invariants(gram) == [1, 1, 1, 1, 1, 1, 2, 2, 2, 288, 288]
    gram[0][0] += 1
    assert verify.smith_invariants(gram) != [1, 1, 1, 1, 1, 1, 2, 2, 2, 288, 288]


# ---------------------------------------------------------------- Lean

def lean_run(source):
    env = {**os.environ, "ELAN_OFFLINE": "1"}
    return subprocess.run([LEAN, "--stdin"], input=source, capture_output=True, text=True, env=env)


def test_lean_file_regenerates():
    assert (HERE / "Audit.lean").read_text() == gen_lean.render()


def test_lean_certificate_compiles_clean():
    src = (HERE / "Audit.lean").read_text()
    assert "sorry" not in src and "native_decide" not in src and "import" not in src
    res = lean_run(src)
    out = res.stdout + res.stderr
    assert res.returncode == 0, out
    assert "warning" not in out and "error" not in out, out
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    lines = [ln for ln in out.splitlines() if "depends on axioms" in ln or "does not depend" in ln]
    assert len(lines) == 7, out
    for ln in lines:
        if "depends on axioms" in ln:
            axioms = ln.split("[", 1)[1].rstrip("]").split(",")
            assert {a.strip() for a in axioms} <= allowed, ln


LEAN_MUTATIONS = (
    ("C pairing", "def vC : List Int := [1,", "def vC : List Int := [3,"),
    ("remainder modulus", "% 44 ≠ 0", "% 45 ≠ 0"),
    ("ruling sign", "def rulingRow : List Int := [0, -1,", "def rulingRow : List Int := [0, 1,"),
    ("obstructed set", "[(2, 1, 5, 2), (3, 1, 5, 2), (1, 2, 5, 3)]", "[(2, 1, 5, 2), (3, 1, 5, 2)]"),
)


@pytest.mark.parametrize("name,old,new", LEAN_MUTATIONS)
def test_lean_mutation_rejected(name, old, new):
    src = (HERE / "Audit.lean").read_text()
    assert src.count(old) == 1, name
    res = lean_run(src.replace(old, new))
    assert res.returncode != 0 and "error" in res.stdout + res.stderr, name
