from copy import deepcopy
from fractions import Fraction as F
import json
import re
import subprocess

import pytest

from control import PI_BOUNDS, ZETA_BOUNDS, family_verdict
from reproduce import HERE, build_ks, build_screen, formula, lean_source, make_handoff, read


def walk(node, path=()):
    if path:
        yield path
    if isinstance(node, dict):
        for key, child in node.items():
            yield from walk(child, (*path, key))
    elif isinstance(node, list):
        for key, child in enumerate(node):
            yield from walk(child, (*path, key))


def get_expected():
    screen = build_screen()
    ks = build_ks(None)
    control = formula()
    return make_handoff(screen, ks, control)


def canonical_json(value):
    return json.dumps(value, sort_keys=True, allow_nan=False)


HANDOFF_PATHS = list(walk(read("wave24_handoff.json")))


@pytest.mark.parametrize("path", HANDOFF_PATHS, ids=lambda path: ".".join(map(str, path)))
def test_each_handoff_node_mutation(path):
    actual = read("wave24_handoff.json")
    expected = get_expected()
    assert canonical_json(actual) == canonical_json(expected)
    amended = deepcopy(actual)
    target = amended
    for step in path[:-1]:
        target = target[step]
    target[path[-1]] = {"changed_value": True}
    assert canonical_json(amended) != canonical_json(expected)


def test_decisive_literature_and_database_numbers():
    screen = build_screen()
    rows = {row["id"]: row for row in screen}
    assert len(rows) == 78
    assert sum(r["eligible"] for r in rows.values()) == 12
    assert rows["dP8 exchange Appendix A"]["o7_cube"] == "0"
    assert rows["dP8 exchange Appendix A"]["chi_hat"] == -420
    assert round(rows["dP8 exchange Appendix A"]["tau_string_corrected"], 4) == 2.1888
    assert rows["dP8 exchange Appendix A"]["T3"] == "OPEN"
    assert rows["K3 fibre anti-D3 example"]["o7_cube"] == "15"
    assert rows["Orientifolded dP0 SU5"]["o7_cube"] == "198"
    assert rows["Chiral fibre appendix"]["o7_cube"] == "6"
    assert rows["Chiral fibre main"]["T3"] == "FAIL"
    assert rows["Chiral fibre anti-D3 Whitney variant"]["o7_cube"] == "10"
    assert rows["dP6 main, E3"]["chi_hat"] == -132
    ks = build_ks(None)
    assert ks["hodge_pairs"] == 112 and ks["reflexive_polytopes"] == 429
    assert ks["pairs_at_one_dP5_exact_threshold_raw"] == 111
    assert ks["pairs_at_two_dP5_exact_threshold_raw"] == 0
    assert ks["witness_chi_hat_max_at_min_op_charge"] == -784
    assert ks["high_tadpole_reflection_chi_hat"] == 0
    assert family_verdict(screen, ks["database_grade"]) == "REOPEN-POSSIBLE"
    rows["dP8 exchange Appendix A"]["T3"] = "PASS"
    assert family_verdict(screen, ks["database_grade"]) == "REOPEN-CANDIDATE"


def test_exact_constant_endpoints():
    def alternating(m, n):
        return sum((F((-1)**k, (2*k+1)*m**(2*k+1)) for k in range(n)), F(0))
    # Even truncation bounds arctan below. The next partial sum bounds it above.
    pi_lo = 16*alternating(5, 10) - 4*alternating(239, 11)
    pi_hi = 16*alternating(5, 11) - 4*alternating(239, 10)
    assert PI_BOUNDS[0] < pi_lo < pi_hi < PI_BOUNDS[1]
    scale = 10**16
    n = 3000
    floor_sum = sum(scale // k**3 for k in range(1, n + 1))
    zeta_lo = F(floor_sum, scale) + F(1, 2*(n+1)**2)
    zeta_hi = F(floor_sum+n, scale) + F(1, 2*n**2)
    assert ZETA_BOUNDS[0] < zeta_lo < zeta_hi < ZETA_BOUNDS[1]


def test_grade_input_mutation(monkeypatch):
    import reproduce
    original_read = reproduce.read
    inputs = original_read("model_inputs.json")
    first = inputs[0]
    first["o7_class"] = [4, -1, -1, -1]
    monkeypatch.setattr(reproduce, "read", lambda name: inputs if name == "model_inputs.json" else original_read(name))
    changed = reproduce.build_screen()[0]
    assert changed["chi_hat"] == 392
    assert changed["tau_string_corrected"] is None
    assert changed["T2"] == "OPEN"


def test_serialized_replay_and_hygiene():
    def invalid(value):
        raise ValueError(value)
    for path in HERE.glob("*.json"):
        assert json.loads(path.read_text(), parse_constant=invalid) is not None
    screen = build_screen()
    assert screen == read("screen.json")
    assert build_ks(None) == read("ks_count.json")
    assert formula() == read("control_formula.json")
    assert lean_source(screen) == (HERE / "Threshold.lean").read_text()
    decisions = (HERE / "decisions.tsv").read_text().splitlines()
    assert len(decisions) == len(set(decisions))
    assert len({item.split("\t")[0] for item in decisions}) == len(decisions)
    assert all(len(item.split("\t")) == 3 for item in decisions)
    assert not any(HERE.glob("*.png")) and not any(HERE.glob("*.pdf"))
    banned = bytes((111, 114, 120))
    for path in HERE.iterdir():
        if path.is_file():
            assert banned not in path.read_bytes().lower()
    lean = (HERE / "Threshold.lean").read_text()
    assert not re.search(r"\b(?:sorry|native_decide)\b", lean)
    report = (HERE / "report.md").read_text()
    assert get_expected()["verdict"] in report
    assert report.rpartition("## ")[2].startswith("Honest Open Limits")
    git = subprocess.run(["git", "log", "-1", "--format=%B"], cwd=HERE, capture_output=True)
    if git.returncode == 0:
        assert banned not in git.stdout.lower()
    else:
        assert b"not a git repository" in git.stderr
