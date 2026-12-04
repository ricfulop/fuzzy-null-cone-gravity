import copy
import csv
import json
import re
import subprocess
import unicodedata
from fractions import Fraction as Q
from pathlib import Path

import pytest

from handoff import build, read
from replay_audit import ancestry

HERE = Path(__file__).resolve().parent


@pytest.fixture(scope="session", autouse=True)
def clean_bytecode():
    yield
    for p in HERE.glob("__pycache__/*.pyc"):
        p.unlink()
    cache = HERE/"__pycache__"
    if cache.is_dir() and not any(cache.iterdir()):
        cache.rmdir()


def audit_files():
    return [p for p in HERE.iterdir() if p.is_file() and not p.name.startswith(".")]


def reject_constant(value):
    raise ValueError(value)


def reject_duplicate_keys(pairs):
    result = dict(pairs)
    assert len(result) == len(pairs)
    return result


def test_strict_json():
    for p in HERE.glob("*.json"):
        value = json.loads(p.read_text(), parse_constant=reject_constant, object_pairs_hook=reject_duplicate_keys)
        json.dumps(value, allow_nan=False)


def test_text_control_characters_and_banned_token():
    token = chr(111)+chr(114)+chr(120)
    for p in audit_files():
        value = p.read_text()
        assert not {c for c in value if unicodedata.category(c) == "Cc" and c not in "\n\t"}, p
        assert token not in p.name.lower() and token not in value.lower(), p


def test_decisions_and_report():
    with (HERE/"decisions.tsv").open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == len({r["id"] for r in rows}) == len({r["decision"] for r in rows})
    assert all(set(r) == {"id", "stage", "decision", "rationale"} and all(r.values()) for r in rows)
    report = (HERE/"report.md").read_text()
    assert all(x in report for x in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN", "Certified versus numerical"))
    assert re.findall(r"^## (.+)$", report, re.M)[-1] == "Honest Open Limits"
    assert not [p for p in audit_files() if p.suffix in {".png", ".pdf", ".svg"}]


def test_git_ancestry_and_commit_message():
    assert ancestry("HEAD") == read("upstream_replay.json")["audit_ancestry_exit"]
    assert ancestry(read("upstream_replay.json")["upstream"]) == read("upstream_replay.json")["upstream_ancestry_exit"]
    names = subprocess.check_output(["git", "diff", "--name-only", "35f67a9", "HEAD"], cwd=HERE, text=True)
    assert all(Path(n).parent.name == HERE.name for n in names.splitlines())
    messages = subprocess.check_output(["git", "log", "--format=%B", "35f67a9..HEAD"], cwd=HERE, text=True)
    assert chr(111)+chr(114)+chr(120) not in messages.lower()


@pytest.mark.parametrize("name,charts", [("e1s_certificate.json", 39), ("gen_certificate.json", 39),
                                        ("row33_certificate.json", 44)])
def test_projective_smoothness_certificates(name, charts):
    data = read(name)
    rec = data["smoothness"]
    assert data["gauge_cubic_smooth_mod_p"] and rec["all_unit"]
    assert rec["prime"] == 32003
    assert charts == rec["chart_count"] == len(rec["charts"]) == len({tuple(c["cone"]) for c in rec["charts"]})
    assert all(c["unit"] for c in rec["charts"])


def test_row43_obstruction_and_glue():
    r = read("intersection.json")["row43"]
    assert r["rank_L"] == r["conditions_rank"] == 10 and r["ambient_divisor_rank_lower_bound"] == 6
    assert r["chi"] == 1056 and r["c2_squared"] == 832 and r["smith"] == [1]*6+[3, 3, 144, 144]
    assert r["G_squared"] == "2" and Q(r["chi"], 24)-Q(r["G_squared"])/2 == Q(r["N_D3"]) == 43
    assert r["x_order"] == 12 and r["basis_319_rank"] == 5
    assert r["corrected_flux_agrees"] and not r["printed_flux_agrees"]
    s, residual, total = (r["surfaces"][k] for k in ("sec_e1|s", "E1s_residual", "E1_line"))
    assert Q(s["G"])+Q(s["c2"])/2 == Q(s["x"]) == Q(11, 3)
    assert Q(residual["x"]) == Q(34, 3)
    assert all(Q(s[k])+Q(residual[k]) == Q(total[k]) for k in ("G", "c2", "x"))
    assert r["K_order"] == 3888 and r["K_perp_order"] == 48
    assert {k for k, rec in r["surfaces"].items() if Q(rec["x"]).denominator > 1} == {"sec_e1|s", "E1s_residual"}
    actual = read("e1s_certificate.json")["surfaces_QQ"]
    assert actual["e1"]["nonempty_charts"] == 8
    assert all(v["contained"] and v["smooth"] and v["dimension_two"] for v in actual.values())


def test_row43_escape_and_family_values():
    r = read("intersection.json")["row43"]
    escape = r["escape"]
    assert escape["fibre_divisor_degrees"]["e1"] == "-1"
    assert escape["necessary_survivors"] == [{"a": "-3/2", "G_S": "-14", "x_S": "-11",
                                             "N_D3": "32", "x_same_line": "13", "x_skew_line": "29/2"}]
    assert escape["cartan_orthogonal_square"] == "82/9"
    assert escape["cartan_orthogonal_necessary_survivors"] == [{"a": "3", "G_S": "28", "x_S": "31", "N_D3": "2"}]
    assert escape["cartan_candidate_marked_multiplier"] == 4
    for n in range(-40, 41):
        assert ((Q(2*n, 9)+3).denominator == 1) == (n % 9 == 0)
    assert r["family_checks"]["9"] == {"mark_S": "5", "N_D3": "35", "x_order": 4}
    assert r["family_checks"]["18"] == {"mark_S": "7", "N_D3": "8", "x_order": 1}


def test_row33_and_gram():
    r = read("intersection.json")["row33"]
    assert r["smith"] == [1]*5 + [3, 3, 3, 48, 144]
    assert r["x_order"] == 4 and len(r["surfaces"]) == 22 and r["sec_e1_y_projects_to_x_mod_L"]
    assert all(Q(s["x"]).denominator == 1 for s in r["surfaces"].values())
    assert r["K_order"] == 11664 and r["K_perp_order"] == r["K_perp_order_with_g32"] == 16
    assert r["six_family"] == {"x_order": 1, "N_D3": "24"}
    gram = r["four_section_gram"]
    assert gram["projected_perp"] == [["8", "1", "0", "0"], ["1", "6", "0", "-1"],
                                      ["0", "0", "10", "0"], ["0", "-1", "0", "8"]]
    assert gram["orthogonal_kernel_rank"] == 0 and gram["leading_minors"][-1] == "3680"
    surfaces = read("row33_certificate.json")["surfaces_mod_p"]
    assert all(s["contained"] and s["dimension_two"] for s in surfaces.values())
    assert {k for k, s in surfaces.items() if not s["smooth"]} == {"g32_x", "g32_y"}
    assert [r["g32_split_classes"][k]["x"] for k in ("g32_x", "g32_y")] == ["63", "84"]


def test_parity_scope():
    p = read("intersection.json")["parity_probe"]
    assert int(p["c2_graph_C"]) % 2 == p["reference_parity"] == 1
    assert int(p["c2_section_e1_s"]) % 2 == 0


def test_upstream_replayed_and_mutated():
    replay = read("upstream_replay.json")
    assert replay["committed_files"] == 73 and replay["mirror_byte_identical"]
    assert replay["text_control_hits"] == {} and replay["changed_json_after_excluding_timing"] == []
    assert replay["pytest"] == dict(passed=27, failed=0, skipped=0, warnings=0)
    assert replay["lean"] == dict(theorems=22, version="4.36.0", warnings=0, sorry=0,
                                 axioms=["Classical.choice", "Quot.sound", "propext"], live_mutations_killed=5)
    assert len(replay["reproduce_stages"]) == 22
    assert len(replay["mutations"]) == 6 and all(m["failed_as_expected"] for m in replay["mutations"])
    assert not replay["independent_x_test"]["failed_as_expected"] and replay["paired_x_mutation_detected"]


def leaves(value, path=()):
    if isinstance(value, dict):
        for key, child in value.items():
            yield from leaves(child, (*path, key))
    elif isinstance(value, list) and value:
        for key, child in enumerate(value):
            yield from leaves(child, (*path, key))
    else:
        yield path


def check_handoff(candidate, expected):
    return json.dumps(candidate, sort_keys=True, allow_nan=False) == json.dumps(expected, sort_keys=True, allow_nan=False)


def test_all_handoff_leaves_fail_live_mutation():
    rec = read("audit_handoff.json")
    expected = build()
    assert check_handoff(rec, expected)
    for path in leaves(rec):
        changed = copy.deepcopy(rec)
        parent = changed
        for key in path[:-1]:
            parent = parent[key]
        parent[path[-1]] = {"planted": True}
        assert not check_handoff(changed, expected), path
