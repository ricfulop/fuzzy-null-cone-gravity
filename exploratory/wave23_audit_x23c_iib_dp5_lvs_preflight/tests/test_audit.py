"""Audit X23C test suite: hygiene, headline numbers (recomputed live where cheap), handoff
integrity with one mutation per field, key-input mutations, and live Lean mutations."""

import copy
import csv
import json
import os
from pathlib import Path
import subprocess

import pytest

import charges_audit
import check_lean
import e3_ext_audit
import geometry_audit
import lvs_checks
import make_handoff
import reproduce
import rerun_23c
import solver_control

HERE = Path(__file__).resolve().parent.parent
OUT = HERE / "outputs"
FOLDER = "exploratory/wave23_audit_x23c_iib_dp5_lvs_preflight/"
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
TOKEN = (chr(111) + chr(114) + chr(120)).encode()
REQUIRED_ENV = {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
                "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}
SEVERITIES = {"CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"}


def load(name):
    with open(OUT / (name + ".json")) as fh:
        return json.load(fh)


def roundtrip(obj):
    return json.loads(json.dumps(obj, sort_keys=True, allow_nan=False))


def git(*args):
    return subprocess.run(["git", *args], cwd=HERE, capture_output=True, text=True)


def deliverable_files():
    skip = {"__pycache__"}
    return sorted(p for p in HERE.rglob("*") if p.is_file() and not (set(p.parts) & skip))


def read_tsv(name):
    with open(HERE / name, newline="") as fh:
        return list(csv.reader(fh, delimiter="\t"))


# ---------------------------------------------------------------- hygiene
def test_json_files_are_strict_rfc8259():
    def reject(token):
        raise ValueError("non-finite constant " + token)
    files = [p for p in deliverable_files() if p.suffix == ".json"]
    assert len(files) >= 8
    for p in files:
        with open(p) as fh:
            obj = json.load(fh, parse_constant=reject)
        json.dumps(obj, allow_nan=False)


def test_banned_token_absent_from_files_paths_and_history():
    for p in deliverable_files():
        assert TOKEN not in str(p.relative_to(HERE)).lower().encode()
        with open(p, "rb") as fh:
            assert TOKEN not in fh.read().lower(), p
    log = git("log", "--format=%B", BASE + "..HEAD")
    assert log.returncode == 0
    assert TOKEN not in log.stdout.lower().encode()
    branch = git("rev-parse", "--abbrev-ref", "HEAD").stdout
    assert TOKEN not in branch.lower().encode()


def test_environment_caps_declared():
    assert reproduce.ENV == REQUIRED_ENV
    assert rerun_23c.ENV == REQUIRED_ENV


def test_decisions_have_no_duplicates():
    rows = read_tsv("decisions.tsv")
    body = [tuple(r) for r in rows[1:]]
    assert len(body) >= 10
    assert len(set(body)) == len(body)
    assert len({r[0] for r in body}) == len(body)
    assert all(len(r) == 3 and all(x.strip() for x in r) for r in body)


def test_findings_labels_and_tally_match_handoff():
    rows = read_tsv("findings.tsv")[1:]
    labels = {r[0]: r[2] for r in rows}
    assert set(labels.values()) <= SEVERITIES
    assert all(r[3] in {"certified", "numerical"} for r in rows)
    h = make_handoff.build()
    assert {k: v for k, v in labels.items() if k.startswith("F")} == h["per_finding"]
    assert {k: v for k, v in labels.items() if k.startswith("A")} == h["audit_findings"]
    tally = {s: sum(1 for v in labels.values() if v == s) for s in SEVERITIES}
    assert tally == h["severity_tally"]


def test_report_structure():
    with open(HERE / "report.md") as fh:
        text = fh.read()
    headings = [line for line in text.splitlines() if line.startswith("## ")]
    assert headings[-1] == "## Honest Open Limits"
    for needed in ("## Verdict", "## Certified versus numerical", "## Core Link moved (erratum 36)"):
        assert needed in headings
    for fid in ["F%02d" % i for i in range(1, 11)] + ["A%02d" % i for i in range(1, 11)]:
        assert fid in text, fid
    for word in ("CONFIRMED", "NOT REPRODUCED", "NO-GO", "HOLD", "VERIFIED_PASS", "MAJOR", "MINOR",
                 "OPEN", "Link 3", "C1"):
        assert word in text


def test_changes_confined_to_folder_and_no_quarantined_ancestor():
    committed = git("diff", "--name-only", BASE, "HEAD").stdout.split()
    pending = [line[3:] for line in git("status", "--porcelain", "-uall").stdout.splitlines()]
    for path in committed + pending:
        assert path.startswith(FOLDER), path
    for bad in ("c3c4dca", "a0a5f68", "417c8be"):
        assert git("merge-base", "--is-ancestor", bad, "HEAD").returncode == 1


def test_sources_manifest_matches_fetch_script():
    rows = {r[0]: r for r in read_tsv("sources.tsv")[1:]}
    import fetch_sources
    for s in fetch_sources.SOURCES:
        assert rows[s["id"]][2] == s["url"] and rows[s["id"]][3] == s["sha256"]
        if "extract" in s:
            assert rows[s["id"] + "/" + s["extract"]][3] == s["extract_sha256"]
    assert not any(p.suffix == ".dat" for p in deliverable_files())


# ---------------------------------------------------------------- headline numbers, recomputed
def test_geometry_recomputed_live():
    live = roundtrip(geometry_audit.compute())
    assert live == load("geometry_audit")
    assert (live["h11"], live["h21"], live["euler"]) == (4, 52, -96)
    assert live["c2_dot_J"] == [40, 4, 4, 4]
    assert live["intersections_J_basis"] == {"k_bbb": 4, "k_222": 4, "k_333": 4, "k_444": 4}
    o = live["orientifold"]
    assert (o["chi_O7"], o["o3_count"], o["D5_cubed"], o["c2_dot_D5"]) == (88, 0, 20, 68)
    assert (o["h11_plus_minus"], o["h21_plus_minus"], o["dim_H3_minus"]) == ([4, 0], [7, 45], 92)
    assert all(v is True for v in live["comparison"].values() if isinstance(v, bool))
    assert live["kahler"]["swiss_cheese"]["character_2_2_1_1_degree_on_D2_D3_D4"] == [0, 1, 1]


def test_charges_recomputed_live():
    live = roundtrip(charges_audit.compute())
    assert live == load("charges_audit")
    b = live["budget"]
    assert (b["hidden_covering"], b["visible_covering"], b["flux_plus_mobile_D3_covering"],
            b["flux_plus_mobile_D3_quotient"]) == (-48, 8, 40, 20)
    for row in live["so8"].values():
        assert row["Q_D3_covering"] == row["brane_by_brane"]
        assert row["d5_charge_zero"] and row["d7_charge_zero"]
    for row in live["sp1"].values():
        assert row["Q_D3_covering"] == row["source_formula"]


def test_e3_ext_recomputed_live():
    live = roundtrip(e3_ext_audit._clean(e3_ext_audit.compute()))
    assert live == load("e3_ext_audit")
    for S in ("D3", "D4"):
        assert live["bare_E3_SO8"][S]["ext_dims_0_to_3"] == [0, 8, 8, 0]
        assert live["bare_E3_SO8"][S]["map_independent"]
        assert live["sp1_rank2_E3"][S]["ext_dims_0_to_3"] == [0, 20, 20, 0]
        assert live["sp1_rank2_E3"][S]["tangent"]["h0_T_S(1)"] == 10
    odd = live["odd_flux_E3"]
    assert odd["n_roots"] == 24 and odd["all_roots_ext_zero"] and odd["root_lattice_gram_det"] == 4
    assert all(r["ext"] == {"D3": [0, 0, 0, 0], "D4": [0, 0, 0, 0]} and r["f2"] == -2
               and r["h0_O_C_f"] == 0 and r["orientifold_image_equals_self"] for r in odd["roots"])
    d7 = live["d7_deformations"]
    assert d7["complex_deformations"]["Ext1_GG_is_map_deformations_only"]
    assert d7["no_H1_type_D7_D7_class"] and d7["every_H0_class_is_an_ambient_tachyon_entry"]


def test_lvs_recomputed_live():
    live = roundtrip(lvs_checks.compute())
    assert live == load("lvs_checks")
    mc = live["model1_control"]
    assert abs(mc["V_s_bound_corrected_uplift"]["chi_eff"] - 0.00860) < 5e-6
    assert abs(mc["V_s_bound_source_uplift_normalization"]["chi_eff"] - 4.40) < 5e-3
    assert 5.96 < mc["max_V_s_table4"] < 5.97
    assert all(r["bare_E3_S_over_2pi"] < 0 for r in mc["table4"]["chi_eff"])
    assert live["dp6_lvs"]["matches_23C"]


def test_solver_published_point_recomputed_live():
    stored = load("solver_control")
    live = roundtrip(solver_control.published_point_scan())
    assert live == stored["published_point"]
    assert solver_control.flux_charge(solver_control.PUBLISHED["tuple"]) == stored["flux_charge_Q"] == 18
    assert abs(live["baseline_23C_frame"]["max_abs_F"] - 522.7776) < 1e-3
    assert live["min_max_abs_F"] > 1.0
    assert stored["verdict"] == "NOT_REPRODUCED"
    assert not stored["classical_multistart"]["matches_published_within_5pct"]
    assert stored["gv"]["table_ratios_favour"] == "(2 pi i)^-3"


def test_rerun_23c_record():
    rr = load("rerun_23c")
    assert rr["pytest_exit"] == 0 and rr["pytest_counts"] == {"passed": 67}
    assert rr["handoff_field_paths"] == rr["handoff_mutation_tests_passed"] == 47
    assert rr["lean_rerun_identical_to_committed"] and rr["lean_rerun"]["warnings"] == 0
    assert len(rr["lean_rerun"]["theorems"]) == 5 and len(rr["lean_rerun"]["mutations"]) == 3
    assert rr["gv_file_equals_arxiv_raw"] is False


# ---------------------------------------------------------------- Lean, live
def test_lean_compiles_and_mutations_are_live():
    live = check_lean.run()
    assert live == load("lean_validation")
    assert live["compile_exit_code"] == 0 and live["errors"] == 0 and live["warnings"] == 0
    assert not live["sorry_in_code"] and not live["native_decide_in_code"]
    assert live["axioms_within_standard_set"]
    assert live["live_mutations"] == len(live["mutations"]) >= 3


# ---------------------------------------------------------------- key-input mutations
def test_mutation_visible_multiplicities_break_the_budget(monkeypatch):
    assert charges_audit.visible_sector()["ch2_sum"] == 8
    monkeypatch.setattr(charges_audit, "LARGE_MULTIPLICITIES", (12, 8, 13, 7, 12, 8, 7, 14))
    vis = charges_audit.visible_sector()
    assert vis["ch2_sum"] != 8 and vis["rank"] != 0


def test_mutation_tachyon_domain_breaks_map_independence():
    good = e3_ext_audit.ext_e3_d7((0,) * 6, [0] * 8, [1] * 8)
    assert good["ext_dims_0_to_3"] == [0, 8, 8, 0] and good["map_independent"]
    bad = e3_ext_audit.ext_e3_d7((0,) * 6, [1] * 8, [1] * 8)
    assert not bad["map_independent"]


def test_mutation_non_root_flux_is_not_a_witness():
    root = (0, 0, 1, -1, 0, 0)
    assert e3_ext_audit.ext_e3_d7(root, [0] * 8, [1] * 8)["ext_dims_0_to_3"] == [0, 0, 0, 0]
    assert e3_ext_audit.ext_e3_d7((0,) * 6, [0] * 8, [1] * 8)["ext_dims_0_to_3"] != [0, 0, 0, 0]


def _euler_and_c2():
    Y = geometry_audit.space()
    D, L, J = geometry_audit.divisor_polys()
    c2, c3 = geometry_audit.chern(D, L)
    return int(Y.integrate(c3 * L * L)), [int(Y.integrate(c2 * x * L * L)) for x in J]


def test_mutation_geometry_input_changes_euler(monkeypatch):
    assert _euler_and_c2() == (-96, [40, 4, 4, 4])
    monkeypatch.setattr(geometry_audit, "L_CLASS", (4, 2, 2, 3))
    assert _euler_and_c2()[0] != -96
    # the full pipeline refuses the mutated input through its internal Riemann-Roch check
    with pytest.raises(AssertionError):
        geometry_audit.compute()


# ---------------------------------------------------------------- handoff integrity
with open(HERE / "wave24_handoff.json") as _fh:
    HANDOFF = json.load(_fh)


def leaf_paths(node, parent=()):
    items = node.items() if isinstance(node, dict) else enumerate(node) if isinstance(node, list) else None
    if items is None:
        yield parent
        return
    for key, child in items:
        yield from leaf_paths(child, parent + (key,))


LEAVES = list(leaf_paths(HANDOFF))


def get(node, path):
    for k in path:
        node = node[k]
    return node


def mutate(value):
    if isinstance(value, bool):
        return not value
    if isinstance(value, int):
        return value + 1
    if isinstance(value, float):
        return value * 1.1 + 1e-3
    if isinstance(value, str):
        return value + "_mutated"
    if value is None:
        return 0
    raise TypeError(type(value))


def handoff_ok(h):
    return h == make_handoff.build()


INDEPENDENT = {
    ("recommendation",): "HOLD", ("core_link",): 3, ("core_link_criterion",): "C1",
    ("geometry", "h11"): 4, ("geometry", "h21"): 52, ("geometry", "euler"): -96,
    ("geometry", "chi_O7"): 88, ("geometry", "o3_count"): 0, ("geometry", "h21_plus_minus"): [7, 45],
    ("geometry", "dim_H3_minus"): 92, ("tadpole", "hidden_covering"): -48,
    ("tadpole", "visible_covering"): 8, ("tadpole", "flux_plus_mobile_D3_covering"): 40,
    ("tadpole", "flux_plus_mobile_D3_quotient"): 20, ("e3", "unfluxed_ext_dims_D3"): [0, 8, 8, 0],
    ("e3", "unfluxed_ext_dims_D4"): [0, 8, 8, 0], ("e3", "mass_matrix_rank_for_every_holomorphic_d7_vev"): 0,
    ("e3", "odd_flux_witness", "n_roots_per_dp5"): 24,
    ("e3", "odd_flux_witness", "ext_dims_all_roots"): [0, 0, 0, 0],
    ("e3", "sp1_rank2_omega_S", "ext_dims_D3"): [0, 20, 20, 0],
    ("solver", "verdict"): "NOT_REPRODUCED", ("solver", "baseline_max_abs_F"): 522.78,
    ("solver", "flux_charge_Q"): 18, ("verdicts", "six_core_hour_e3_computation"): "NO-GO",
    ("verdicts", "geometry_and_orientifold"): "CONFIRMED",
    ("lvs_control", "junghans_V_s_bound_corrected", "chi_eff"): 0.0086,
    ("lvs_control", "junghans_V_s_bound_source_normalization", "chi_eff"): 4.4,
    ("remote_spend_usd",): 0, ("push",): False, ("pull_request",): False,
    ("severity_tally", "CRITICAL"): 0, ("severity_tally", "MAJOR"): 5,
}


def test_handoff_file_equals_rebuild_from_outputs():
    assert handoff_ok(HANDOFF)
    assert len(LEAVES) >= 100


def test_handoff_independent_headline_values():
    for path, value in INDEPENDENT.items():
        assert get(HANDOFF, path) == value, path


@pytest.mark.parametrize("path", LEAVES, ids=["/".join(map(str, p)) for p in LEAVES])
def test_one_mutation_per_handoff_field(path):
    mutated = copy.deepcopy(HANDOFF)
    parent = get(mutated, path[:-1])
    parent[path[-1]] = mutate(parent[path[-1]])
    assert not handoff_ok(mutated)
