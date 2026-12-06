"""Verify the audit certificates, grade flips and serialized handoff."""
from copy import deepcopy
import csv
from fractions import Fraction as Q
import json
import subprocess

import pytest

from audit_io import BASE, HERE, digest, read
from physics import STENCILS, mean_power, residue_coefficients
from provenance import checks
from reproduce import MIRROR
from verdict import decisions, handoff, measured_grades


@pytest.fixture(scope="session", autouse=True)
def delete_bytecode():
    yield
    for file in HERE.rglob("*.pyc"):
        file.unlink()
    for directory in sorted(HERE.rglob("__pycache__"), key=lambda path: len(path.parts), reverse=True):
        directory.rmdir()


def working_files():
    return [file for file in HERE.rglob("*") if file.is_file() and "__pycache__" not in file.parts]


def test_hygiene():
    banned = bytes((111, 114, 120))
    for p in working_files():
        assert banned not in str(p.relative_to(HERE)).lower().encode()
        assert banned not in p.read_bytes().lower(), p.name
        assert not any(byte < 32 and byte not in {9, 10} or byte == 127 for byte in p.read_bytes()), p.name
        if p.suffix == ".json":
            read(p)
    changed = subprocess.check_output(["git", "diff", "--name-only", BASE, "--"], cwd=HERE).decode().splitlines()
    assert all(path.startswith(f"exploratory/{HERE.name}/") for path in changed)
    subjects = subprocess.check_output(["git", "log", "--format=%B", f"{BASE}..HEAD"], cwd=HERE)
    assert banned not in subjects.lower()
    for name in ("decisions.tsv", "findings.tsv"):
        with (HERE / name).open() as handle:
            rows = list(csv.reader(handle, delimiter="\t"))
        assert len({row[0] for row in rows[1:]}) == len({tuple(row) for row in rows[1:]}) == len(rows)-1
    assert (HERE/"report.md").read_text().split("## Honest Open Limits")[1].count("\n## ") == 0
    assert {p.suffix for p in working_files()} <= {".py", ".json", ".lean", ".txt", ".sh", ".tsv", ".md"}


def test_artifact_mirror():
    assert subprocess.run(["diff", "-r", str(HERE), str(MIRROR)], capture_output=True, check=False).returncode == 0


def test_audit_provenance_and_budget():
    assert read("provenance.json") == checks()
    p = read("provenance.json")
    assert p["all_in_scope"] and p["design_identical"] and all(p["gate_pins"].values())
    assert p["release_total_files"] == 76 and not p["new_production_results_at_gate"]
    assert not p["unrecognized_file_extensions"]
    assert set(p["applicability"].values()) == {"NOT-APPLICABLE"}
    ledger = read("cpu_ledger.json")
    assert not ledger["remote_usd"]
    assert sum(r["cpu_seconds"] for r in ledger["jobs"]) < 9000
    assert sum(r["cpu_seconds"] for r in ledger["jobs"] if r["job"] == "r5") < 1800
    assert all(r["cpu_seconds"] < 1800 and r["load_start"] <= 16 and r["threads_max"] <= 2 for r in ledger["jobs"])


def test_exact_residues_and_controls():
    assert [residue_coefficients(s) for s in STENCILS] == [Q(313, 2500), Q(629, 20000), 0, 0]
    assert all(mean_power(0, a, b) == 1 for a, b, _ in STENCILS)
    t = read("channel.json")
    assert (t["bkz_612_A_coefficient"], t["mutant_A_coefficient"]) == (-1, -2)
    assert Q(t["bosonic_slack"][0]) > Q("4.404113806")
    assert t["dgv_tree_box_contains"] and t["nonzero_a3_archived"] == ["I5_off_slice"]


def test_h10_and_regular_cover():
    h = read("h10.json")
    assert Q(h["primary"]["R2"][0]) > Q("-2.091")
    assert h["primary"]["R3"] == h["diagnostic"]["R1"]
    expected_lower = map(Q, ("53.0589", "26.4436", "13.0502", "6.1818"))
    assert all(Q(p["min_slack"]) > lo for p, lo in zip(h["pieces"].values(), expected_lower, strict=True))
    reg = read("regularity.json")
    assert sum(reg["archived_leaf_counts"].values()) == 83234 and reg["archived_all_tiled_rho_le_quarter"]
    assert all(Q(p["det_min"]) > 0 and Q(p["inverse_c_hulls"][0][0]) > 0 for p in reg["pieces"].values())
    assert all(len(p["null_ray_witnesses"]) == 5 for p in reg["pieces"].values())
    assert all(Q(p["conditional_A_upper_if_A_le_g0"]) < 506**2 for p in reg["pieces"].values())


def test_r5_float_has_scope():
    r = read("r5.json")
    assert 17359 < r["cf3"]["cond_2"] < 17360
    assert 324 < r["cf5"]["cond_2"] < 325
    assert r["cf3"]["schur"] < 0 and r["cf5"]["schur"] < 0
    assert r["cf3"]["abs_a3_by_piece_edges"][0][0] == pytest.approx(2818.48, abs=0.01)


def test_upstream_replay_status():
    p = read("upstream_status.json")
    assert (p["pytest"]["passed"], p["pytest"]["failed"]) == (53, 0)
    assert (p["archive_pytest"]["passed"], p["archive_pytest"]["failed"]) == (51, 2)
    assert (p["reproduce"]["passed"], p["reproduce"]["failed"]) == (52, 1)
    assert (p["pytest"]["warning"], p["pytest"]["skipped"]) == (0, 0)
    assert p["reproduce_figures_pass"]
    assert p["archive_c5_cli"]["exit"] == 1 and p["archive_c5_cli"]["last_line"].startswith("TypeError")
    assert "lean/status.json" in p["reproduce_changed_files"]
    assert len(p["lean"]["theorems"]) == 17 and p["lean"]["mutations_killed"] == 6
    assert p["lean"]["warnings"] == 0 and p["lean"]["sorry_free"]
    assert p["raw_counts"] == {"INVALID": 15, "UNDECIDED": 22}


def test_c5_independent_adversaries():
    c = read("c5_adversaries.json")
    assert len(c["records"]) == 15
    mismatches = {name for name, rec in c["records"].items() if rec["git"]["qualified_class"] != rec["expected"]}
    assert mismatches == {"empty_converted_box", "truncated_shift", "reversed_conversion_interval"}
    for name in ("lower_edge_inseparable", "upper_edge_inseparable"):
        assert "not separable" in c["records"][name]["archive"]["reason"]
    for name in ("tampered_sha_only", "shifted_outside", "reviewed_sha_only", "complete_large_tail"):
        rec = c["records"][name]
        assert rec["git"]["qualified_class"] == rec["archive"]["qualified_class"] == rec["expected"]
    v02 = c["archive_vseries_changes"]["V02_sha256_only_binding_replay"]
    assert v02["archive"]["provenance_binding"] == "sha256-only"
    assert v02["archive"]["qualified_class"] == "UNDECIDED[UNVERIFIED]"
    assert v02["git"]["qualified_class"] == "PASS[REPLAY-BENCHMARK]"
    assert c["link1_definition"] == {"definition_bytes_digest_mismatch": "LINK1-CONDITIONAL",
                                     "single_item_ir_list": "LINK1-CONDITIONAL", "synthetic_positive": "LINK1-PASS"}


def test_lean_proof_hygiene():
    r = read("lean_status.json")
    text = (HERE/"Audit.lean").read_text()
    assert r["sha256"] == digest(text.encode())
    assert "\nimport " not in text and "native_decide" not in text
    assert r["version"].startswith("Lean (version 4.36.0")
    assert (r["exit"], r["warnings"], r["sorry"]) == (0, 0, 0)
    assert r["theorems"] == len(r["axioms_by_theorem"]) == 8
    assert set().union(*map(set, r["axioms_by_theorem"].values())) <= {"propext", "Classical.choice", "Quot.sound"}
    assert len(r["mutations"]) == 3 and all(r["mutations"].values())


def test_erratum_51_grade_flip():
    baseline = measured_grades()
    assert decisions(baseline)["pilot"].startswith("PILOT-FAIL AMENDED")
    changed = dict(baseline, G4="OPEN")
    assert decisions(changed)["pilot"] != decisions(baseline)["pilot"]
    assert decisions(baseline)["H10"] == "CLOSED CONFIRMED"
    assert decisions(dict(baseline, H10="FAIL"))["H10"] == "OPEN"
    controlled = dict(baseline, C5_SHA_portability="PASS")
    assert decisions(controlled)["C5_v2_1"] == "NOT-READY"
    assert decisions(dict(controlled, C5_adversaries="PASS"))["C5_v2_1"] == "READY"


def test_channel_measurement_mutation_flips_audit(monkeypatch):
    import verdict

    def change_channel(name):
        data = read(name)
        if name == "channel.json":
            data["row_coefficients"]["R1"] = "0"
        return data

    monkeypatch.setattr(verdict, "read", change_channel)
    mutated = verdict.measured_grades()
    assert mutated["G2_channel"] == "REFUTED"
    assert verdict.decisions(mutated)["pilot"].startswith("INCOMPLETE")


def validate(value):
    return json.dumps(value, allow_nan=False, sort_keys=True) == json.dumps(handoff(), allow_nan=False, sort_keys=True)


def test_release_handoff():
    assert validate(read("wave24_handoff.json"))


def paths(value, prefix=()):
    if isinstance(value, (list, dict)):
        items = enumerate(value) if isinstance(value, list) else value.items()
        for key, child in items:
            child_path = (*prefix, key)
            yield child_path
            yield from paths(child, child_path)


HANDOFF_FIELDS = list(paths(read("wave24_handoff.json")))


@pytest.mark.parametrize("path", HANDOFF_FIELDS, ids=[".".join(map(str, path)) for path in HANDOFF_FIELDS])
def test_each_handoff_field_mutation(path):
    altered = deepcopy(read("wave24_handoff.json"))
    parent = altered
    for key in path[:-1]:
        parent = parent[key]
    parent[path[-1]] = {"audit_mutation": True}
    assert not validate(altered), path
