"""Handoff mutations, arithmetic replays and deliverable hygiene."""
from copy import deepcopy
import csv
import json
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory
from pathlib import Path

import pytest

from evidence import freeze_grade, higgs_grade, operator_grade
from proton import LIMITS, OBS, phase_space, tau
from reproduce import FROZEN, ROOT, aggregate, build_handoff
from selection import FAMILIES, SM_6Y, check_hypercharge
from verdict import DESIGN, m02

LEAN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")


def strict_json(path):
    def reject(value):
        raise ValueError(f"Nonstandard JSON constant {value}")

    def unique_keys(pairs):
        out = {}
        for key, value in pairs:
            if key in out:
                raise ValueError(f"Duplicate key {key}")
            out[key] = value
        return out

    return json.loads(path.read_text(), parse_constant=reject, object_pairs_hook=unique_keys)


@pytest.fixture(scope="session", autouse=True)
def clean_bytecode():
    yield
    for path in ROOT.rglob("*.pyc"):
        path.unlink()
    for path in sorted(ROOT.rglob("__pycache__"), reverse=True):
        path.rmdir()
    assert not list(ROOT.rglob("*.pyc"))


@pytest.fixture(scope="session")
def checked_data():
    return aggregate()


def test_historical_controls_and_two_integrators(checked_data):
    controls = checked_data["controls"]
    expected = DESIGN["controls"]
    for name in ("high_loop2_GeV", "high_legacy_pdg_GeV", "split_loop2_GeV"):
        assert controls[name] == pytest.approx(expected[name], rel=expected["relative_scale_tolerance"])
    assert controls["high_independent_22E_equations_GeV"] == pytest.approx(controls["high_loop2_GeV"], rel=0.0001)
    assert controls["historical_scan_fit_dlog10MS_dmt"] == pytest.approx(-1.864, abs=0.005)
    assert controls["local_dlog10MS_dmt"] == pytest.approx(-1.639, abs=0.005)
    assert 8e26 < min(controls["gut4d_tau_years"]) < max(controls["gut4d_tau_years"]) < 3e27
    assert controls["gut4d_gauge"]["delta3"] == pytest.approx(-3.791, abs=0.002)
    assert controls["gut4d_proton_grade"] == controls["unsuppressed_proton_grade"] == controls["fitted_threshold_grade"] == "FAIL"
    assert checked_data["gauge"]["max_Radau_DOP853_delta_alpha_inverse_at_Mstr"] < 1e-7


def test_grade_flip_from_recomputed_physical_grades(checked_data):
    bhop = checked_data["per_vacuum"]["BHOP"]
    assert m02(bhop["grades"]) == bhop["M02"] == "M02-CONDITIONAL"
    changed = dict(bhop["grades"], freeze=freeze_grade(False, obstructed=True))
    assert m02(changed) == "M02-FAIL"
    assert operator_grade(["COMPUTED", "EXACT_ZERO"]) == "PASS"
    assert operator_grade(["COMPUTED", "OPEN"]) == "OPEN"
    assert higgs_grade([1e11], [1e10, 1e12]) == "PASS"
    assert higgs_grade([1e9], [1e10, 1e12]) == "FAIL"
    assert all(v["strict_tier_A"] == "FAIL" for v in checked_data["per_vacuum"].values())


def test_spectrum_and_exact_charge_filters(checked_data):
    assert check_hypercharge([-2, -2, -2, 3, 3])
    assert not check_hypercharge([-4, -4, -4, 6, 6])
    rules = checked_data["operator_rules"]
    for family, (string, _) in FAMILIES.items():
        q = sum(SM_6Y[leg.lstrip("-")] * (-1 if leg.startswith("-") else 1)
                for leg in string.split())
        assert q == 0, family
    for op in ("QLd", "LLe", "udd", "LHu"):
        assert rules["BHOP"][op]["3BL"] == -3
        assert rules["BHOP"][op]["min_vev_insertions"] == 1
        assert bool(rules["m8"][op]["allowed_by_full_lattice"]) == (op == "LHu")
    assert all(not rules["m8"][q]["allowed_by_full_lattice"] for q in ("Yu", "Yd"))
    assert all(rules["m8"][q]["allowed_by_full_lattice"] for q in ("QQQL", "uude", "duql"))
    assert all(rules["m7"][q]["min_vev_insertions"] == 0 for q in ("QLd", "LLe", "udd"))
    gauge = checked_data["gauge"]
    assert gauge["BHOP_tr_6Y_3BL"] == 144
    assert sum(row["multiplicity"] for row in gauge["BHOP_broken_root_classes"]) == 32
    assert gauge["mixed_tr_6Y_theta"]["m4"] == gauge["mixed_tr_6Y_theta"]["m8"] == 0
    assert not FROZEN["sheets"]["BHOP"]["complete"]


def test_headline_gauge_higgs_and_proton(checked_data):
    gauge = checked_data["gauge"]["common_visible_only"][1]
    assert gauge["Mstr_GeV"] == pytest.approx(3.689e17)
    assert gauge["required_delta_relative_SU2"] == pytest.approx([-7.910, 0, 1.974], abs=0.002)
    central = checked_data["Higgs"]["3"][4]
    assert central["roots_by_tan_beta_GeV"][0][0] == pytest.approx(1.4105e11, rel=1e-4)
    assert central["tan_beta_at_M02_endpoints"][0] == pytest.approx(1.32936, rel=1e-4)
    p = checked_data["proton"]
    assert LIMITS["nu_K"] > OBS["published_SK90_years"]["nu_K"]
    assert p["bounds"]["e_pi"]["single_LEFT_C6_max_GeV^-2"] == pytest.approx(7.17e-32, rel=0.002)
    assert p["bounds"]["nu_K"]["single_LEFT_C6_max_GeV^-2"] == pytest.approx(1.784e-31, rel=0.002)
    assert p["rows"][0]["unit_product_years"]["e_pi"] == pytest.approx(2.58e11, rel=0.01)
    assert p["rows"][0]["unit_product_years"]["nu_K"] == pytest.approx(5.46e11, rel=0.01)
    assert p["physical_lower_envelope_years"] == p["physical_upper_envelope_years"] == {"e_pi": None, "nu_K": None}
    # Coherent cancellation within one channel, and sum over orthogonal flavors.
    assert tau("e_pi", [1 + (-1)]) is None
    assert tau("e_pi", [1, -1]) == pytest.approx(tau("e_pi", [1]) / 2)
    assert phase_space("e_pi") > phase_space("nu_K")


def paths(tree, parent=()):
    for key, value in (enumerate(tree) if isinstance(tree, list) else tree.items()):
        loc = (*parent, key)
        yield loc
        if isinstance(value, (dict, list)):
            yield from paths(value, loc)


def assert_handoff(actual, expected):
    assert actual == expected


def test_recompute_archive_and_reject_every_handoff_mutation(checked_data):
    archived = strict_json(ROOT / "results.json")
    # Re-serialize the recomputation to normalize tuples to JSON arrays.
    recomputed = json.loads(json.dumps(checked_data, allow_nan=False))
    assert archived == recomputed
    expected = build_handoff(recomputed)
    handoff = strict_json(ROOT / "wave24_handoff.json")
    assert_handoff(handoff, expected)
    for position in paths(handoff):
        altered = deepcopy(handoff)
        parent = altered
        for part in position[:-1]:
            parent = parent[part]
        parent[position[-1]] = {"deliberate_mutation": True}
        with pytest.raises(AssertionError):
            assert_handoff(altered, expected)


def test_lean_with_three_live_mutations():
    leanfile = ROOT / "Certificates.lean"
    content = leanfile.read_text()
    result = subprocess.run([LEAN, leanfile], capture_output=True, text=True, check=True)
    assert result.stderr == ""
    assert result.stdout.count("axioms") == 8
    assert "warning" not in result.stdout.lower()
    axioms = {word.strip() for names in re.findall(r"depends on axioms: \[([^\]]+)\]", result.stdout)
              for word in names.split(",")}
    assert axioms <= {"propext", "Classical.choice", "Quot.sound"}
    assert not re.search(r"\bsorry\b|native_decide", content)
    with TemporaryDirectory(dir=ROOT) as directory:
        dst = Path(directory) / "Mutated.lean"
        for before, after in [("(0, 3)", "(0, 6)"), ("(48,16)", "(48,15)"), ("[0,-2,-3]", "[0,-2,-4]")]:
            assert before in content
            dst.write_text(content.replace(before, after, 1))
            change = subprocess.run([LEAN, dst], capture_output=True, text=True, check=False)
            assert change.returncode != 0 and "error:" in change.stdout


def test_deliverable_hygiene():
    for path in ROOT.rglob("*.json"):
        strict_json(path)
    forbidden = bytes([111, 114, 120])
    for path in ROOT.rglob("*"):
        if not path.is_file() or path.suffix == ".pyc":
            continue
        assert forbidden not in path.name.lower().encode()
        if path.suffix in {".md", ".py", ".lean", ".json", ".tsv"}:
            assert forbidden not in path.read_bytes().lower(), path
    if shutil.which("git"):
        versioned = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=ROOT,
                                   capture_output=True, check=False)
        if versioned.returncode == 0:
            messages = subprocess.check_output(["git", "log", "--format=%s", DESIGN["base"] + "..HEAD"], cwd=ROOT)
            assert forbidden not in messages.lower()
    report = (ROOT / "report.md").read_bytes()
    assert not any(c == 127 or (c < 32 and c not in {9, 10}) for c in report)
    assert report.decode().split("\n## ")[-1].startswith("Honest Open Limits")
    for tsv in ("decisions.tsv", "operators.tsv", "sources.tsv"):
        with (ROOT / tsv).open() as stream:
            rows = list(csv.reader(stream, delimiter="\t"))
        assert len(rows) == len(set(map(tuple, rows)))
        assert all(len(row) == len(rows[0]) for row in rows)
        if tsv == "operators.tsv":
            assert {(r[0], r[1]) for r in rows[1:]} == {
                (vacuum, operator)
                for vacuum in [*DESIGN["targets"], "m1"] for operator in FAMILIES
            }


def test_plot_format_and_fonts():
    from PIL import Image

    files = ROOT / "figures"
    with Image.open(files / "m02_diagnostics.png") as image:
        assert image.size == (2040, 795)
        assert image.info["dpi"] == pytest.approx((300, 300), abs=0.02)
    fonts = subprocess.check_output(["/opt/homebrew/bin/pdffonts", files / "m02_diagnostics.pdf"], text=True)
    names = {row.split()[0].split("+")[-1] for row in fonts.splitlines()[2:] if row.strip()}
    assert names == {"ArialMT", "Arial-BoldMT"}
