"""Check the exact results, numeric benchmarks and packaged artifacts."""

import copy
import csv
from fractions import Fraction
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess

from PIL import Image
import pytest

from control import evaluate, stretch_certificate
from geometry import ROOT, build_geometry
from phenomenology import evaluate as pheno


def strict_json(path):
    def reject(value):
        raise ValueError(value)
    return json.loads(path.read_text(),parse_constant=reject)


@pytest.fixture(scope="session",autouse=True)
def clean_bytecode():
    yield
    for path in ROOT.rglob("*.pyc"):
        path.unlink()
    for directory in sorted(ROOT.rglob("__pycache__"), key=lambda p:len(p.parts), reverse=True):
        directory.rmdir()


@pytest.fixture(scope="session")
def geometry():
    return build_geometry()


@pytest.fixture(scope="session")
def handoff(geometry):
    return evaluate(geometry)


@pytest.fixture(scope="session")
def benchmark():
    return pheno()


def test_geometry_replays(geometry):
    assert json.loads(json.dumps(geometry,allow_nan=False))==strict_json(ROOT/"p39_geometry_16b.json")
    assert geometry["K3"]==18
    assert geometry["h11_base"]==8
    assert len(geometry["maximal_cones"])==18
    assert len(geometry["wall_rows"])==27
    assert sum(geometry["c2_D_degrees"])==24
    assert geometry["push_c3_coefficient_of_K2"]==-10
    h=geometry["fourfold"]
    assert (h["h11"],h["h21"],h["h31"],h["h22"],h["euler"])==(13,4,76,392,558)


def test_divisor_cohomology(geometry):
    candidates=[d["divisor"] for d in geometry["toric_divisors"] if d["vertical_h"]==[1,0,0,0]]
    assert candidates==[2,6,11]
    assert [d["K2_D"] for d in geometry["toric_divisors"]]==[3,0,3,0,0,6,0,0,0,0,6]
    assert [d["vertical_chi"] for d in geometry["selected_nontoric_pullback_divisors"]]==[-9,-441]
    assert geometry["W2_W3_rational_fiber_components"]["component_h"]==[1,0,1,0]


def test_live_certificate_mutation(geometry):
    modified=copy.deepcopy(geometry["wall_rows"])
    # Replacing one true supporting wall with the zero functional
    # represents a mis-transcribed wall and must reject the witness.
    modified[0]["basis_intersections"]=[0]*8
    with pytest.raises(AssertionError):
        stretch_certificate(modified)


def test_control_replays_and_headlines(handoff):
    assert json.loads(json.dumps(handoff,allow_nan=False))==strict_json(ROOT/"moduli_handoff.json")
    assert handoff["stretch"]["tau_min_at_unit_stretch"]=="84"
    assert handoff["stretch"]["max_min_invariant_curve_E_area_squared"]=="13/42"
    last=handoff["control_scan"][-1]
    assert last["volume_supremum_squared"]=="17576/81"
    assert last["ratio_times_4pi2"]=="45/208"
    low,high=map(Fraction,last["infimum_rational_bracket"])
    assert low<last["gks_ratio_infimum"]<high<Fraction(1,20)
    assert handoff["explicit_interior_ratio_witness"]["relative_correction"]<0.05
    assert handoff["all_cone_gks_obstruction_at_requested_thresholds"] is False
    assert handoff["auxiliary_toric_instanton_ansatz"]["axionic_nullity_at_least"]==5


def test_flux_and_null_gap(handoff):
    assert handoff["placeholder_flux"]=={"chi_over_24":"93/4","Q_chirality":"5/4",
                                        "N_D3_initial_after_chirality":"22","h31":76}
    assert handoff["weak_coupling_double_cover_sensitivity_only"]["chi_shifted"]==-12
    for name in ("g_s","V_E_vacuum","tau_i_vacuum","M_s_GeV","M_KK_lowest_GeV",
                 "M_KK_cycle","m_3_over_2_GeV","species_scale_GeV",
                 "C5_matching_gap_GeV","full_hessian_spectrum"):
        assert handoff[name] is None


def test_gauge_and_proton_replay(benchmark):
    frozen=strict_json(ROOT/"gauge_and_proton.json")
    # Use tolerance on platform-dependent integration. Exact charges and
    # fractional group traces are compared without tolerance.
    c=benchmark["couplings"]["benchmark"]
    cp=frozen["couplings"]["benchmark"]
    assert c["M12_GeV"]==pytest.approx(cp["M12_GeV"],rel=1e-9)
    assert c["delta3_minus_delta2"]==pytest.approx(0.0356468263,abs=1e-7)
    scan=benchmark["couplings"]["alpha_s_and_susy_scale_scan"]
    assert min(x["delta3_minus_delta2"] for x in scan)==pytest.approx(-0.3847,abs=0.0001)
    assert max(x["delta3_minus_delta2"] for x in scan)==pytest.approx(0.2531,abs=0.0001)
    assert frozen["KK_threshold_structure"]==benchmark["KK_threshold_structure"]
    assert frozen["proton_operators"]==benchmark["proton_operators"]
    pion,kaon=benchmark["proton"]
    assert pion["RPV_product_max_2TeV_for_unit_conversion"]==pytest.approx(3.506e-25,rel=0.001)
    assert kaon["illustrative_lifetimes_years"]["dimension5_unit_coefficient_wino_dressed"]==pytest.approx(5.052e17,rel=0.001)


def test_lean_certificate():
    source=(ROOT/"Bookkeeping.lean").read_bytes()
    audit=strict_json(ROOT/"lean_verification.json")
    assert "version 4.36.0" in audit["version"]
    assert audit["source_sha256"]==hashlib.sha256(source).hexdigest()
    assert source.startswith(b"import Init\n")
    assert not re.search(rb"\b(sorry|native_decide)\b",source)
    assert audit["statement_count"]==19
    assert audit["warnings"]==audit["sorry"]==0
    assert set().union(*map(set,audit["axioms_by_statement"].values()))<={"propext","Classical.choice","Quot.sound"}
    assert len(audit["mutations"])==4
    assert len({m["first_affected_theorem"] for m in audit["mutations"]})==4
    assert all(m["exit_code"]==1 and "error:" in m["first_error"] for m in audit["mutations"])


def test_png_pdf_and_fonts():
    for pic in ROOT.glob("*.png"):
        assert pic.with_suffix(".pdf").is_file()
        with Image.open(pic) as opened:
            assert opened.format=="PNG"
            assert opened.info["dpi"]==pytest.approx((300,300),abs=0.01)
            assert opened.width>=1200
    assert (ROOT/"control_bounds.png").exists()
    for pdf in ROOT.glob("*.pdf"):
        rows=subprocess.check_output(["/opt/homebrew/bin/pdffonts",pdf],text=True).splitlines()[2:]
        assert rows
        for row in rows:
            assert row.split()[0].split("+")[-1] in {"ArialMT","Arial-BoldMT"}
            assert re.search(r"\byes\s+yes\s+yes\b",row)
    assert "$" not in (ROOT/"control_figure.py").read_text()


def test_strict_json_sources_and_decisions():
    assert len(list(ROOT.glob("*.json")))==4
    for path in ROOT.glob("*.json"):
        strict_json(path)
    for filename,key in (("sources.tsv","url"),("decisions.tsv","id")):
        with (ROOT/filename).open() as file:
            rows=list(csv.DictReader(file,delimiter="\t"))
        assert len(rows)>=10
        assert len({row[key] for row in rows})==len(rows)
        assert len({tuple(row.values()) for row in rows})==len(rows)
        if key=="url":
            assert all(re.fullmatch("[0-9a-f]{64}",r["sha256"]) for r in rows)
        else:
            assert len({r["decision"] for r in rows})==len(rows)


def test_release_boundaries():
    banned=bytes((111,114,120))
    for path in ROOT.iterdir():
        if path.is_file():
            assert banned not in path.name.lower().encode()
    report=(ROOT/"report.md").read_text()
    assert all(f"## {i} ·" in report for i in range(1,8))
    assert report.split("\n## ")[-1].startswith("Honest Open Limits")
    assert set(re.findall(r"^\*\*([A-Z_]+)\*\* \[",report,re.M))<={"CRITICAL","MAJOR","MINOR","VERIFIED_PASS","OPEN"}
    assert os.environ["OMP_NUM_THREADS"]==os.environ["OPENBLAS_NUM_THREADS"]==os.environ["MKL_NUM_THREADS"]=="2"
    assert os.environ["TORCH_NUM_THREADS"]=="4"
    assert os.environ["ELAN_OFFLINE"]==os.environ["PYTHONDONTWRITEBYTECODE"]=="1"
    root=subprocess.check_output(["git","rev-parse","--show-toplevel"],cwd=ROOT,text=True).strip()
    base="35f67a9beda43ede9f3e26620517ffbb4a975e1b"
    assert subprocess.run(["git","merge-base","--is-ancestor","c3c4dca","HEAD"],cwd=root).returncode==1
    assert subprocess.run(["git","merge-base","--is-ancestor",base,"HEAD"],cwd=root).returncode==0
    log=subprocess.check_output(["git","log","--format=%B",f"{base}..HEAD"],cwd=root)
    assert banned not in log.lower()
    paths=subprocess.check_output(["git","diff","--name-only",base,"HEAD"],cwd=root,text=True)
    prefix=str(ROOT.relative_to(Path(root)))+"/"
    assert all(path.startswith(prefix) for path in paths.splitlines())
