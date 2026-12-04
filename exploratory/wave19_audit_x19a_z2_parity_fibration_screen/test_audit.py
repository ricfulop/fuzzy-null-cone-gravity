"""Exact checks and publication hygiene for the audit."""
from copy import deepcopy
import csv
from functools import lru_cache
import json
from pathlib import Path
import shutil
import subprocess

import pytest

from reproduce import computation
from upstream_check import BASE, PIN, ancestry, bad_controls

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


@pytest.fixture(scope="session", autouse=True)
def remove_bytecode():
    yield
    for folder in HERE.rglob("__pycache__"):
        if not any(piece.startswith(".checkout-") for piece in folder.parts):
            shutil.rmtree(folder)
    for path in HERE.rglob("*.pyc"):
        if not any(piece.startswith(".checkout-") for piece in path.parts):
            path.unlink()


@lru_cache
def computed():
    return computation()


def strict_read(path):
    def reject(x):
        raise ValueError(x)
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=reject)


def test_f2_and_escapes():
    ev, h = computed()
    f2 = h["F2"]
    assert f2["height_vector_K_W2_W3"] == [2, "-1/2", "-2/3"]
    assert f2["top_orbits"] == [4, 4, 8]
    assert f2["min_tree_ratio"] == "11/5"
    assert f2["Y31_witness_K_S7_S9"] == ["3/2", "5/2", 1]
    assert f2["Y31_equal_twist_ratio"] == "29/5"
    assert f2["d3_off_min"] == "8/5"
    assert f2["joint_threshold_floor_relative_to_common_target"] == "3/8"
    ia = ev["F2"]["lin_weigand_IA"]
    assert ia["stack_height_coefficients"] == ["-1/2", "-2/3"]
    assert ia["equal_coupling_points"] == [[1, 1, 0]]
    assert "c2" in ia["trivial_and_generically_unit"]
    assert ev["F2"]["su3_pure_triplet_abs"] == ["1/3", "2/3"]
    assert len(ev["F2"]["diagonal_heights"]) == 2
    assert all(d["stack_coefficient"] == 0 for d in ev["F2"]["diagonal_heights"])
    for reps in ev["F2"]["height_representatives"].values():
        assert [r["stack_coefficient"] for r in reps] == ["-1/2", "-2/3"]
    for combo in ev["F2"]["combinations"]:
        if combo["orbit_size"] == 8:
            assert combo["minimum"][0] == "3/2"
            assert combo["certificates_2vK_minus_3"]


def test_parent_elimination_and_parity():
    ev, h = computed()
    f5 = h["F5"]
    assert f5["canonical_K_S7_S9"] == [1, 2, 0]
    assert f5["sin2"] == "3/8"
    assert f5["charges_u_antiquark_Y_prime"] == ["-2/3", "-2/3"]
    assert f5["inherited_parity_u_antiquark"] == 0
    assert f5["surviving_u_antiquark_locus"] == "d10*d6 - d7*d9"
    assert not f5["forbids_all_UDD_with_three_down_families_under_inherited_Z2"]
    assert f5["continuous_up_and_rpv_assignments"] == 3
    assert f5["continuous_full_mssm_assignments"] == 0
    assert f5["ordinary_nonabelian_branches_excluding_Q"] == 7
    assert [item["collision_power_removed"] for item in ev["F5"]["resultants"]] == [2, 1, 1, 0, 0]
    assert ev["F5"]["F2_e0_cross_term"] == "-2*d10*d5*d7*d8"
    assert ev["F5"]["coordinate_components"][1] == {
        "component": ["-2/3", "1/3", [1, 0]], "dropped": 1, "node": "f0", "unit": True}


def test_gut_full_nef_cones():
    ev, h = computed()
    g01 = h["G01"]
    assert len(g01["kernel_ranks"]) == 3
    assert all(row == [0]*9 for row in g01["kernel_ranks"].values())
    assert g01["nef_extreme_ray_counts"] == [9, 12, 10]
    assert g01["flat_compatible_primitive_rays"] == [4, 1, 1]
    assert [min(b["K2S_on_rays"]) for b in ev["G01"]] == [5, 7, 9]
    assert len(ev["G01"][0]["isotropic_mixed_K"]) == 6
    for base in ev["G01"]:
        assert base["K_cube"] == 30 and base["K_nef"]
        assert base["min_mixed_K"] > 0
        assert all(x > 0 for x in base["isotropic_mixed_K"])


def test_discrete_selection():
    ev, h = computed()
    assert h["S2_pass"] == ["Y31_M2", "Y32_M1", "G01_tau41"]
    for name in h["S2_pass"]:
        operators = ev["selection"][name]["operator_parities"]
        assert operators["QQQL"] == operators["udue"] == 0
    assert ev["selection"]["lepton"]["operator_parities"]["UDD"] == 0
    assert ev["selection"]["baryon"]["operator_parities"]["LQD"] == 0


def assert_handoff(value):
    assert value == computed()[1]


def assert_evidence(value):
    assert value == computed()[0]


def test_serialized_science_and_full_handoff():
    assert_evidence(strict_read(HERE / "evidence.json"))
    assert_handoff(strict_read(HERE / "handoff.json"))


def leaf_paths(obj, prefix=()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from leaf_paths(v, (*prefix, k))
    elif isinstance(obj, list):
        for k, v in enumerate(obj):
            yield from leaf_paths(v, (*prefix, k))
    else:
        yield prefix


def test_every_handoff_leaf_mutation_breaks_consistency():
    frozen = strict_read(HERE / "handoff.json")
    for keys in leaf_paths(frozen):
        changed = deepcopy(frozen)
        cursor = changed
        for key in keys[:-1]:
            cursor = cursor[key]
        cursor[keys[-1]] = "mutated value"
        with pytest.raises(AssertionError):
            assert_handoff(changed)


def test_serialized_gram_rank_mutation_fails():
    corrupted = strict_read(HERE / "evidence.json")
    corrupted["G01"][0]["toric"][0]["gram_rank"] = 99
    with pytest.raises(AssertionError):
        assert_evidence(corrupted)


def test_hygiene():
    token = bytes((111, 114, 120))
    all_files = {p.relative_to(HERE).as_posix(): p.read_bytes() for p in HERE.iterdir() if p.is_file()}
    all_files.update({p.relative_to(HERE).as_posix(): p.read_bytes()
                      for p in (HERE / "inputs").rglob("*") if p.is_file()})
    assert all(token not in name.lower().encode() and token not in raw.lower()
               for name, raw in all_files.items())
    assert not bad_controls(all_files)
    for name in all_files:
        if name.endswith(".json"):
            strict_read(HERE / name)
    report = (HERE / "report.md").read_text()
    assert "\n## Honest Open Limits\n" in report
    assert all(label in report for label in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"))
    with (HERE / "decisions.tsv").open() as stream:
        records = list(csv.reader(stream, delimiter="\t"))
    assert len({row[0] for row in records}) == len(records) == len({tuple(row) for row in records})
    assert list(ancestry(ROOT, PIN).values()) == list(ancestry(ROOT, "HEAD").values()) == [0, 1, 1, 1]
    message = subprocess.check_output(["git", "log", "-1", "--format=%B"], cwd=ROOT)
    assert token not in message.lower()
    delta = subprocess.check_output(["git", "diff", "--name-only", BASE, "HEAD"], cwd=ROOT, text=True)
    assert all(name.startswith(f"exploratory/{HERE.name}/") for name in delta.splitlines())


def test_upstream_replay_evidence():
    run = strict_read(HERE / "upstream_hygiene.json")
    assert run["baseline_rc"] == run["lean_rc"] == run["reproduction_rc"] == run["mirror_diff_rc"] == 0
    assert run["baseline_summary"].startswith("24 passed in ")
    assert not run["reproduction_delta"] and not run["control_characters"]
    lean = run["lean"]
    assert lean["baseline"]["theorems"] == 15
    assert lean["baseline"]["warnings"] == lean["baseline"]["sorry"] == 0
    assert set(lean["baseline"]["axioms_used"]) <= {"propext", "Classical.choice", "Quot.sound"}
    assert lean["n_live_mutations_breaking"] == 6
    assert [mutation["rc"] for mutation in run["mutations"]] == [1, 1, 1, 0]
    assert max(run["start_loads"]) <= 24
