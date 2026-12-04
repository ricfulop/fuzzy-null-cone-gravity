import copy
import csv
import json
import re
import subprocess
import tempfile
from math import exp, pi, sqrt
from pathlib import Path

import pytest

from control_math import D, F_UP, bound_gate, junghans_bound, pilot_gate
from e3_math import dims, witness
from reproduce import FINDINGS, FREEZE, control_results, handoff
from solver_math import ARCHIVE_SHA, leading_control

ROOT = Path(__file__).resolve().parent
LEAN = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
LEAN_MUTATIONS = (
    ("length = 24", "length = 23", "rootChecks"),
    ("= [0, 8, 8, 0]", "= [0, 7, 7, 0]", "extChecks"),
    ("(85962, 10000000)", "(95962, 10000000)", "controlChecks"),
)
LEAN_STANDARD = {"propext", "Classical.choice", "Quot.sound"}


def strict_bad_constant(value):
    raise ValueError(f"disallowed JSON token {value}")


def strict_object(pairs):
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError("duplicate JSON key")
    return obj


def read_json(name):
    return json.loads((ROOT / name).read_text(), parse_constant=strict_bad_constant,
                      object_pairs_hook=strict_object)


def canonical(data):
    return json.dumps(data, allow_nan=False, sort_keys=True)


@pytest.fixture(scope="module")
def expected_handoff():
    return json.loads(canonical(handoff()))


def check_handoff(data, expected):
    assert canonical(data) == canonical(expected)


def field_paths(value, base=()):
    if isinstance(value, dict):
        for key, child in value.items():
            path = (*base, key)
            yield path
            yield from field_paths(child, path)
    if isinstance(value, list):
        for index, child in enumerate(value):
            path = (*base, index)
            yield path
            yield from field_paths(child, path)


HANDOFF_PATHS = tuple(field_paths(handoff()))


@pytest.mark.parametrize("path", HANDOFF_PATHS, ids=[".".join(map(str, p)) for p in HANDOFF_PATHS])
def test_handoff_mutation(path, expected_handoff):
    reference = read_json("wave24_handoff.json")
    check_handoff(reference, expected_handoff)
    changed = copy.deepcopy(reference)
    parent = changed
    for part in path[:-1]:
        parent = parent[part]
    parent[path[-1]] = None
    with pytest.raises(AssertionError):
        check_handoff(changed, expected_handoff)


def test_handoff_extra_field(expected_handoff):
    changed = read_json("wave24_handoff.json")
    changed["extra"] = 1
    with pytest.raises(AssertionError):
        check_handoff(changed, expected_handoff)


def test_design_gate_is_frozen_and_reachable():
    gate = read_json("design_gate.json")
    assert all(set(item) == {"PASS", "FAIL", "OPEN"} for item in gate["criteria"].values())
    r = gate["reachability"]
    corrected, original = junghans_bound(56)
    assert round(corrected, 4) == r["expected_corrected_rounded"] == 0.0086
    assert round(original, 2) == r["expected_original_rounded"] == 4.40
    assert bound_gate(r["synthetic_pass_volume"], corrected) == "PASS"
    assert bound_gate(r["deliberate_fail_volume"], corrected) == "FAIL"
    assert bound_gate(None, corrected) == "OPEN"
    assert pilot_gate("FAIL", "OPEN", True, True) == "GO"
    assert pilot_gate("FAIL", "FAIL", True, True) == "STOP"
    assert pilot_gate("FAIL", "OPEN", False, True) == "OPEN"
    assert pilot_gate("FAIL", "OPEN", True, False) == "OPEN"


def test_key_input_mutations_are_detectable():
    assert round(junghans_bound(56, small_count=1)[0], 4) != 0.0086
    assert bound_gate(0.001, junghans_bound(56)[0]) != bound_gate(0.01, junghans_bound(56)[0])
    assert dims((0, 0, 0, 0, 0, 0)) != dims((0, 0, 1, -1, 0, 0))


def test_e3_reproduces():
    out = read_json("fluxed_e3.json")
    assert canonical(out) == canonical(witness())
    assert len({tuple(root) for root in out["roots"]}) == 24
    assert out["ext_dims_each_root"] == [0, 0, 0, 0]
    assert out["ext_dims_unfluxed"] == [0, 8, 8, 0]
    assert out["self_ext1"] == 0
    assert out["suppression_at_gs_0p1"] == pytest.approx(5.1579e-28, rel=2e-5, abs=0)


def test_numerics_and_declared_grades():
    data = read_json("control.json")
    assert canonical(data) == canonical(control_results())
    assert data["tbrane_endpoint"] == "KILL_SCOPED"
    assert F_UP == pytest.approx(0.18218693, rel=1e-8)
    for key, targets in {
        "shifted": (115.614, 2.80154, 0.22416, -32.7354),
        "full": (188.637, 3.98829, 0.37953, -35.8276),
    }.items():
        row = data["rows"][key]
        first = row["minkowski_replay_rows"][0]
        ads = row["ads"]
        computed = (first["V_E"], ads["tau3_E"], ads["matched_reference_V_string"],
                    ads["matched_reference_log10_W0_over_curvature_dressed_A"])
        assert computed == pytest.approx(targets, rel=2e-5)
        assert all(abs(r["scaled_minkowski_residual"]) < 1e-10 for r in row["minkowski_replay_rows"])
        assert all(r["V_string"] > row["tbrane_bound_corrected"] for r in row["minkowski_replay_rows"])
        assert ads["scaled_AdS_potential"] < 0
        assert ads["scaled_tau_hessian_diagonal"] > 0 < ads["scaled_log_V_hessian_schur"]
        assert ads["unit_stretch_diagnostic"] == "FAIL"
        assert ads["matched_reference_xi_over_V_E"] > 0.6
        a = 2 * pi
        tau = ads["tau3_E"]
        # Direct stationarity of the Kähler saddle from perturbing the scaled potential
        # at fixed Einstein-frame volume. Use W0/A_eff determined by the solved point.
        scale = ads["V_E_per_W0_over_Aeff"]

        def tau_potential(t):
            y = scale * exp(-a * t)
            return 8 * a*a * sqrt(t) * y*y / (3 * D) - 4 * a * t * y

        slope = (tau_potential(tau + 1e-5) - tau_potential(tau - 1e-5)) / 2e-5
        assert abs(slope) < 2e-6


def test_solver_replay():
    data = read_json("solver_control_choice.json")
    assert data["archive_sha256"] == ARCHIVE_SHA
    assert canonical(data["leading_replay"]) == canonical(leading_control())
    leading = data["leading_replay"]
    assert leading["covering_Q"] == 112 and leading["quotient_Q"] == 56
    assert leading["actions"] == ["7/29", "1/4"]
    assert leading["q1_q2_M_dot_q"] == [-8, -8]
    assert len(leading["f"]) == len(leading["h"]) == 12
    assert leading["gs"] == pytest.approx(0.01112026, rel=1e-6)
    assert leading["abs_W0"] == pytest.approx(6.45898e-62, rel=1e-6, abs=0)
    full = data["full_finite_GV_replay"]
    assert full["relative_abs_W0_error"] < 0.001
    assert full["max_abs_all_row_F"] < 1e-100
    assert full["replayed_g_s_flux"] == pytest.approx(leading["gs"], rel=1e-7)
    assert full["n_ancillary_gv_rows"] == 1009
    assert all(re.fullmatch(r"[0-9a-f]{64}", sha) for sha in full["member_sha256"].values())


def compile_lean(path):
    return subprocess.run([LEAN, path], cwd=ROOT, capture_output=True,
                          text=True, check=False, timeout=30)


def test_live_lean():
    source = ROOT / "GateJ.lean"
    version = subprocess.run([LEAN, "--version"], capture_output=True, text=True,
                             check=True, timeout=10).stdout
    assert "version 4.36.0" in version
    original = source.read_text()
    assert re.findall(r"^import (\S+)", original, re.M) == ["Init"]
    assert not re.search(r"\b(sorry|native_decide)\b", original)
    result = compile_lean(source)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "warning:" not in result.stdout + result.stderr
    assert len(result.stdout.splitlines()) == len(LEAN_MUTATIONS)
    for line in result.stdout.splitlines():
        bracket = re.search(r"\[(.*?)\]", line)
        if bracket:
            assert set(bracket.group(1).split(", ")) <= LEAN_STANDARD
        else:
            assert "does not depend on any axioms" in line
    with tempfile.TemporaryDirectory(dir=ROOT) as folder:
        for before, after, theorem in LEAN_MUTATIONS:
            assert original.count(before) == 1
            mutant = Path(folder) / "Mutation.lean"
            mutant.write_text(original.replace(before, after, 1))
            failed = compile_lean(mutant)
            assert failed.returncode != 0
            assert "is false" in failed.stdout
            assert f"'{theorem}' depends on axioms: [sorryAx]" in failed.stdout


def test_hygiene():
    banned = "".join(map(chr, (111, 114, 120)))
    assert not any(file.suffix in {".pdf", ".png", ".svg", ".pyc", ".olean"}
                   for file in ROOT.rglob("*") if file.is_file())
    for file in sorted(ROOT.iterdir()):
        if not file.is_file():
            continue
        raw = file.read_bytes()
        assert not any((byte < 32 and byte not in (9, 10)) or byte == 127 for byte in raw)
        assert banned not in raw.decode("utf-8").lower()
        if file.suffix == ".json":
            assert json.dumps(read_json(file.name), allow_nan=False)
    report = (ROOT / "report.md").read_text()
    assert "## Exact conditional results" in report
    assert "## Conventions and numerical control replays" in report
    assert report.rsplit("\n## ", maxsplit=1)[-1].startswith("Honest Open Limits\n")
    for key, severity in FINDINGS.items():
        assert report.count(f"**{key} · {severity}") == 1
    for table in ("decisions.tsv", "sources.tsv"):
        with (ROOT / table).open(newline="") as f:
            rows = list(csv.reader(f, delimiter="\t"))
        assert len({tuple(r) for r in rows}) == len(rows)
        assert len({r[0] for r in rows}) == len(rows)
        assert all(len(row) == len(rows[0]) and all(row) for row in rows)
    # The mirror is standalone, without Git metadata.
    if (ROOT.parents[1] / ".git").exists():
        commit = subprocess.run(["git", "show", "-s", "--format=%B", "HEAD"], cwd=ROOT,
                                check=True, capture_output=True, text=True).stdout
        assert banned not in commit.lower()
        prior = subprocess.run(["git", "show", f"{FREEZE}:exploratory/{ROOT.name}/design_gate.json"],
                               cwd=ROOT, capture_output=True, check=True).stdout
        assert prior == (ROOT / "design_gate.json").read_bytes()
