"""Replay mathematical witnesses and check the audit artifact contract."""
import json
import os
from pathlib import Path
import re
import subprocess

import pytest

import archive_probe
import certificates as cert
import physics

HERE = Path(__file__).resolve().parent


def read_json(name):
    def reject(x):
        raise ValueError(f"Nonfinite token {x}")
    return json.loads((HERE/name).read_text(), parse_constant=reject)


@pytest.fixture(scope="session", autouse=True)
def clean_bytecode():
    yield
    for path, directories, files in os.walk(HERE, topdown=False):
        p = Path(path)
        for name in files:
            if name.endswith(".pyc"):
                (p/name).unlink()
        for name in directories:
            child = p/name
            if name == "__pycache__" and not any(child.iterdir()):
                child.rmdir()


def test_hygiene():
    files = [p for p in HERE.rglob("*") if p.is_file() and p.suffix != ".pyc"]
    banned = bytes([111, 114, 120])
    for path in files:
        assert banned not in str(path.relative_to(HERE)).encode().lower()
        assert banned not in path.read_bytes().lower()
        if path.suffix == ".json":
            read_json(path.name)
    lines = (HERE/"decisions.tsv").read_text().splitlines()
    choices = [line.split("\t") for line in lines]
    assert len(lines) == len(set(lines))
    assert all(len(row) == 4 for row in choices)
    assert len(choices) == len({row[0] for row in choices})
    report = (HERE/"report.md").read_text()
    assert re.findall(r"^## (.+)$", report, flags=re.M)[-1] == "Honest Open Limits"
    assert "Certified versus numerical" in report
    assert all(f"| {probe} |" in report for probe in ("P1", "P2", "P3", "P4"))
    assert all(word in report for word in ("MAJOR", "CRITICAL", "MINOR", "OPEN", "VERIFIED_PASS"))
    figures = [p for p in files if p.suffix in {".pdf", ".png", ".svg"}]
    assert not figures  # No new figure deliverable for this audit.


def test_source_ancestry_when_in_git():
    git = ["git", "-C", str(HERE)]
    inside = subprocess.run([*git, "rev-parse", "--show-toplevel"], capture_output=True)
    if inside.returncode != 0:
        assert "scratch-db17dab4" in str(HERE)
        return
    for revision in ("HEAD", archive_probe.PIN, "312f661", "47eb843"):
        assert subprocess.run([*git, "merge-base", "--is-ancestor", "c3c4dca", revision]).returncode == 1
        assert subprocess.run([*git, "merge-base", "--is-ancestor",
                               archive_probe.BASE, revision]).returncode == 0
    paths = subprocess.check_output([*git, "diff", "--name-only", archive_probe.BASE, "HEAD"], text=True)
    assert all(p.startswith("exploratory/"+HERE.name+"/") for p in paths.splitlines())


def test_phase_floor_and_quadrature():
    data = read_json("physics.json")
    for n, row in enumerate(data["phase"], 2):
        assert row["n"] == n and row["configurations"] == 1200
        assert row["phase_spread"] < 1e-9
        assert row["maximum_log_det_defect"] < 1e-11
        assert row["nonpositive_real_parts"] == 0 and row["minimum_log_floor_ratio"] > 0
        assert row["pfaffian_at_origin"] == 2**(2*(n*n-1))
        assert row["both_signs_imaginary_mass"]
    assert data["su2_diagonal_pf"] and physics.diagonal_pf_identity()
    a64, a128 = (data["anchors"][str(n)][2] for n in (64, 128))
    assert abs(a64-a128) <= 1e-8
    assert abs(a64-physics.su2_anchor(64)) < 1e-13
    assert abs(a128-0.43699099497109) < 1e-13


@pytest.fixture(scope="module")
def dual_data():
    return read_json("replayed_duals.json")


def test_dual_and_primal_certificates(dual_data):
    expected = read_json("sdp.json")
    actual = cert.verify_export(dual_data)
    for key in dual_data:
        for side in ("min", "max"):
            assert actual[key][side]["exact"] == expected[key][side]["exact"]
            assert actual[key][side]["exact_match_archived"]
    assert actual["degree_8"]["relative_width"] == pytest.approx(0.0272393, rel=1e-5)
    assert actual["degree_10"]["relative_width"] == pytest.approx(0.003172426, rel=1e-5)
    problem = cert.symbolic_problem(4)
    for key, original in expected["strict_primal_witnesses"].items():
        assert cert.check_primal(problem, cert.s.Rational(key), list(map(cert.s.Rational, original)))
    lower, upper = sorted(map(cert.s.Rational, expected["strict_primal_witnesses"]))
    assert (upper-lower) > cert.s.Rational("0.01")*cert.s.Rational("0.437")
    # The two observed sides of the 1% mass crossover.
    targets = read_json("physics.json")["anchors"]["128"]
    assert actual["mass_1/2"]["width"]/targets[1] > 0.01 > actual["degree_10"]["width"]/targets[2]


def test_dual_matrix_mutation(dual_data):
    problem = cert.symbolic_problem(4)
    free, blocks, target = cert.reduce_problem(*problem)
    row = dual_data["degree_8"]
    # The exported blocks are re-ordered in the same monomial basis.
    z = [cert.s.Matrix(b).applyfunc(cert.s.Rational) for b in row["min"]["matrices"]]
    z[0][0, 0] = -1
    with pytest.raises(ValueError, match="Invalid dual Gram block"):
        cert.check_dual(free, blocks, target, z)


def assert_p4(mc, radial):
    log = mc["axis"]
    assert log["ess"] >= 100_000 and log["rhat"] < 1.01 and log["tau_int"] < 2
    assert abs(log["mean"]-0.689466993505) < 3*log["standard_error"]
    lo, hi = radial["min"]["decimal"], radial["max"]["decimal"]
    assert lo < log["mean"] < hi
    assert (hi-lo)/log["mean"] == pytest.approx(2.42322, rel=1e-5)


def test_p4_mc_and_mutations():
    mc = read_json("mc.json")
    radial = read_json("sdp.json")["su3_radial"]
    assert_p4(mc["su3"], radial)
    su2 = mc["su2"]["axis"]
    assert abs(su2["mean"]-cert.ANCHOR) < su2["standard_error"]
    mc["su3"]["axis"]["mean"] = 9.0
    with pytest.raises(AssertionError):
        assert_p4(mc["su3"], radial)
    mc = read_json("mc.json")
    radial["min"]["decimal"] = 2.0
    with pytest.raises(AssertionError):
        assert_p4(mc["su3"], radial)


def test_localization_targets():
    loc = read_json("physics.json")["localization"]
    assert abs(loc["omega_minimum"]-4.2046) < 0.0005
    assert abs(loc["omega_correlator_zero"]-loc["omega_minimum"]) < 5e-7
    assert loc["logz_minimum"] == pytest.approx(29.364258086)
    assert all(abs(a/b-1) < 1e-13 for _, a, b in loc["partition_comparisons"])
    assert loc["trivial_contour_residue_pi_power"] == "8960"
    assert loc["total_contour_residue_pi_power"] == "40960"
    assert loc["extent_small_omega"] == pytest.approx(-64/(3*0.05**2), rel=0.01)
    assert loc["extent_large_omega"] == pytest.approx(4.5, rel=0.01)


def test_audited_test_evidence():
    archived = read_json("archive.json")
    assert archived["pytest_exit"] == 0
    assert "20 passed" in archived["pytest"].splitlines()[-1]
    assert len(archived["axioms"]) == 13
    assert archived["lean_mutations"] == 6
    assert [m["exit"] for m in archived["json_mutations"].values()] == [1, 1, 1, 0, 0]


def test_lean_and_four_live_mutations():
    lean = archive_probe.LEAN
    source = (HERE/"Audit.lean").read_text()
    assert all(word not in source for word in ("import", "sorry", "admit", "native_decide"))
    env = {**os.environ, "ELAN_OFFLINE": "1"}
    version = subprocess.check_output([str(lean), "--version"], text=True, env=env)
    assert "4.36.0" in version
    baseline = subprocess.run([str(lean), str(HERE/"Audit.lean")], capture_output=True, text=True, env=env)
    assert baseline.returncode == 0 and not baseline.stderr
    assert len(baseline.stdout.splitlines()) == 4
    assert all("does not depend on any axioms" in line for line in baseline.stdout.splitlines())
    for before, after in (("442", "433"), ("437455", "447455"),
                          ("1868", "205"), ("40960", "40961")):
        assert source.count(before) == 1
        live = subprocess.run([str(lean), "--stdin"], input=source.replace(before, after),
                              text=True, capture_output=True, env=env)
        assert live.returncode != 0 and "error:" in live.stdout
