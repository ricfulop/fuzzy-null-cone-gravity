"""Numerical, provenance and offline proof regression checks."""

from fractions import Fraction as F
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import subprocess

import numpy as np
import pytest

from certificate import HEADER, audit, data, emit, exchange
from diagnose import HERE, LAM
from grid import Grid, contact, local, setup
from sdp import solve
from spectral import SPECTRA, all_plus_coefficient, forward_matter_trace

LEAN = Path(os.environ.get("LEAN_GATE2_BIN", Path.home()/".elan"/"toolchains"/
                           "leanprover--lean4---v4.36.0"/"bin"/"lean"))
PROOF = HERE/"wave14_gate2_no_go.lean"


@pytest.fixture(scope="module")
def bundle():
    return json.loads((HERE/"certificate_results.json").read_text())


def lean(path):
    return subprocess.run([str(LEAN),str(path)],text=True,capture_output=True,check=False,
                          timeout=180)


def test_lean_version_and_axioms(bundle):
    version = subprocess.check_output([str(LEAN),"--version"],text=True)
    assert "version 4.36.0" in version
    proc = lean(PROOF)
    assert proc.returncode == 0, proc.stdout+proc.stderr
    assert not proc.stderr and "warning:" not in proc.stdout
    assert not re.search(r"\bsorry\b", re.sub(r"/-.*?-/", "", PROOF.read_text(),flags=re.S))
    expected = {"propext","Classical.choice","Quot.sound"}
    logs = re.findall(r"depends on axioms: \[([^\]]+)\]", proc.stdout)
    assert len(logs) == 2*len(bundle["bounds"])
    assert all(set(x.split(", ")) <= expected for x in logs)


@pytest.mark.parametrize(("key","replacement","fails_at"),[
    ("rhs",100000000000,"refine8_sign"),
    ("eB",1000000000000,"refine8_sign"),
    ("upperDeficit",0,"refine8_budget"),
])
def test_lean_rejects_corrupted_rational_certificate(bundle,tmp_path,key,replacement,fails_at):
    text = emit({"refine1":bundle["bounds"]["refine1"]})
    fails_at = fails_at.replace("refine8","refine1")
    field = f"refine1_{key}"
    text, count = re.subn(rf"def {field} : Int := -?\d+", f"def {field} : Int := {replacement}", text)
    assert count == 1
    path = tmp_path/"BadCertificate.lean"
    path.write_text(text)
    proc = lean(path)
    assert proc.returncode != 0
    line = text[:text.index("theorem "+fails_at)].count("\n")+1
    # The failure points at a proof line after the mutated obligation.
    assert any(f":{line+offset}:" in proc.stdout for offset in (0,1,2,3)),proc.stdout


def test_exact_binding_to_live_float_data(bundle):
    assert sha256((HERE/HEADER).read_bytes()).hexdigest() == bundle["header_sha256"]
    for f in (1,4,8):
        saved = bundle["bounds"][f"refine{f}"]
        y = [F(v) for v in saved["y"]]
        assert sum(map(abs,y)) == 1
        assert saved == dict(audit(data(Grid(f)),y),a3sq_exchange=exchange(Grid(f),y))
        assert saved["margin"] > .04
        assert bundle["scale"]*(saved["b"]+saved["eB"]) + 170*saved["lower"] < 0
    a,b = (bundle["bounds"][f"refine{j}"]["margin"] for j in (4,8))
    assert abs(a-b)/a < .01
    assert emit(bundle["bounds"]) == PROOF.read_text()


def test_joint_psd_not_coordinate_box():
    nn = np.zeros((1,3))
    psd = np.eye(3)[None,:,:]
    caps = np.ones(2)
    good, _, _ = solve(nn,psd,np.array([.6,.6,.3]),caps)
    outside, _, _ = solve(nn,psd,np.array([.1,.1,.5]),caps)
    assert good["scaled_equality_error"] < 1e-8
    assert good["min_block_eigenvalue"] > 0
    assert outside["phase1"] > .1


def test_exact_cut_normalizations():
    weights = [forward_matter_trace(i) for i in range(3)]
    assert weights == [F(1,240),F(1,80),F(1,20)]
    for name, target in (("SM",F(283,240)),("MSSM",F(85,48))):
        s = SPECTRA[name]
        assert sum(a*b for a,b in zip(weights,(s.scalars,s.weyl,s.vectors))) == target
    assert all_plus_coefficient(SPECTRA["SM"]) == F(1,4)
    assert all_plus_coefficient(SPECTRA["MSSM_SUGRA"]) == 0


def test_contact_dictionary():
    grid = Grid(1)
    system = setup(grid)
    q0,q = grid.q0,system["p"]**2
    z = 0*q
    assert np.allclose(contact(system,"g0"),local(system,q*q,z,1+z,z,1.,0.),atol=1e-14)
    assert np.allclose(contact(system,"g2"),local(system,2*q0*q**3,z,2*q0*q,z,2*q0*q0,2.),atol=1e-14)
    assert np.allclose(contact(system,"g3"),local(system,-q**3*q0*(q-q0),z,-q*q0*(q-q0),z,0.,q0),atol=1e-14)


def test_full_joint_refinement_and_ablation():
    results = json.loads((HERE/"results.json").read_text())
    matched = []
    for f in (1,4,8):
        grid = next(g for g in results if g["grid"] == Grid(f).__dict__)
        cells = {a["name"]:a for a in grid["cases"]}
        assert cells["matched"]["projected_dim"] == 36
        assert cells["matched"]["capped"]
        assert cells["without_mixed"]["phase1"] > .1
        assert cells["without_B3"]["phase1"] < .01
        matched.append(cells["matched"]["phase1"])
    assert min(matched) > .4 and abs(matched[2]-matched[1]) < .01


def test_pdf_font_and_banned_token():
    for pdf in (HERE/"figures").glob("*.pdf"):
        report = subprocess.check_output(["pdffonts",str(pdf)],text=True)
        fonts = report.strip().splitlines()[2:]
        assert fonts and all("Arial" in row.split()[0] for row in fonts)
        assert all(" yes " in row for row in fonts)
    assert list((HERE/"figures").glob("*.pdf"))
    token = bytes((111,114,120))
    for path in HERE.rglob("*"):
        if path.is_file():
            assert token not in path.name.lower().encode()
            assert token not in path.read_bytes().lower(),path


def test_multiprecision_and_conditional_uv_points():
    payload = json.loads((HERE/"supplement_results.json").read_text())
    spots = payload["mp_spot_checks"]
    assert "cf5" in spots[".0001"]
    assert all(check["difference"] < 1e-10 for rows in spots.values() for check in rows.values())
    for row in payload["refined"]:
        results = row["results"]
        assert len(row["exact_spectrum_margins"]) == 3
        for name, exact_margin in row["exact_spectrum_margins"].items():
            assert exact_margin > .04
            assert results[name]["a3"] == 0
            assert results[name]["phase1"] > .6
        witness = results["manufactured_joint_positive_control"]
        assert witness["constructed_mixed_norm"] > 0
        assert witness["scaled_equality_error"] < 1e-5
