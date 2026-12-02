"""Local verification for the exact arithmetic, cut, solver and package."""

import csv
import json
import os
from collections import Counter
from fractions import Fraction
from math import log
from pathlib import Path
import re
import subprocess

import numpy as np
from PIL import Image
import pytest
from scipy.integrate import quad
from scipy.special import eval_jacobi, eval_legendre

from closure import exact_hessian_rank, flux_constraints, gauge_and_closure, search_flux_box
from common import BASELINE, EXPLORATORY, HERE, LEAN, read_result
from controls import audit_grid
from dispersion import arc_coordinates, finite_system, legacy, moments, wave12
from orientifold import PUBLISHED, TILTS, calibrate, real_period, scan, witness
from other_families import beta_vacua_z4z2, flux_aaa, projected_heterotic
from sdp_audit import solve
from spectral import SPECTRA, Spectrum, all_plus_coefficient, forward_matter_trace, matter_weight
from spectral import optical_cut, stripped_mhv_parts


def taken(name):
    return read_result(HERE.name,name)


def test_bulk_witness_and_counting_conventions():
    raw = taken("orientifold_results.json")
    for name, cycles in PUBLISHED.items():
        row = witness(cycles,TILTS[1])
        expected = raw["published_controls"][name]
        assert json.loads(json.dumps(row,allow_nan=False)) == expected
        assert row["rr_total"] == [8]*4
        assert all(k%2 == 0 for k in row["probe_intersections"])
        weights = calibrate([c for _,c in row["rank_and_cycles"]])
        assert min(real_period(c,weights) for _,c in row["rank_and_cycles"]) > 0
    narrow, extended = (summary["sectors"][1] for summary in raw["searches"])
    assert sum(narrow["coincident_wave11_counts"].values()) == 1280
    assert sum(extended["coincident_wave11_counts"].values()) == 1472
    for row in (narrow,extended):
        assert min(map(int,row["coincident_wave11_counts"])) == 7
    assert narrow["chiral_only_counts"].get("1",0) == 0
    assert extended["chiral_only_counts"]["1"] == 64
    assert extended["low_chiral_diagnostics"]["chiral_1_all_disk_cubics_forbidden"] == 64


def test_live_small_bulk_scan_and_rectangular_parity():
    assert "Even" in scan(TILTS[0],4,24)["proof"]
    narrow = scan(TILTS[1],4,24)
    assert sum(narrow["coincident_wave11_counts"].values()) == 1280
    assert min(narrow["coincident_wave11_counts"]) == 7
    assert narrow["invariant_right_coincident_counts"] == {8:32}
    assert narrow["filter_counts"]["low_higgs_one_hidden_rr_balanced"] == 2848
    assert "low_higgs_one_hidden_calibrated" not in narrow["filter_counts"]


def test_cross_family_arithmetic():
    stored = taken("other_families_results.json")
    z6 = flux_aaa()
    assert z6["phase_and_flux_cases"] == 128
    assert z6["necessary_visible_H3_pullback_passes"] == 64
    assert z6["c_probe_parity_fails"] == 0
    assert z6["quark_rank_bounds_among_H3_pullback_passes"] == [2]
    assert z6["arbitrary_integral_invariant_probe_parity"] == "two_times_I_a_plus_I_b"
    assert all(not any(r["rr_after_flux"]) for r in z6["examples"])
    assert stored["Z6prime_BAA_rho6_residual_using_printed_n0_1_and_n0_3"] == [6,0]
    bins = Counter(row["bidoublets_at_coincidence"] for row in beta_vacua_z4z2())
    assert bins == {2: 2, 6: 2}
    assert projected_heterotic()["Higgs_pairs"] == 1
    assert projected_heterotic()["triplets"] == 0


def test_no_threshold_rg_and_disk_selection():
    model = taken("orientifold_results.json")["published_controls"]["He_Li_Sun_model_2"]
    row = gauge_and_closure(model)
    assert row["M_23_GeV"] == pytest.approx(1.0956145138e16)
    assert abs(row["required_hypercharge_inverse_threshold_at_M23"]) > .05
    assert row["Yukawa"]["sum_of_diagonal_Chan_Paton_charges"] == (0,-2)
    assert row["Yukawa"]["up_and_down_disk_rank"] == [0,0]
    assert row["Yukawa"]["physical_CKM"] is None
    for case in row["conditional_closure"]:
        assert case["closure_16pi2GNMs2"] == pytest.approx(case["closure_RHS"],rel=1e-13)
        assert max(map(abs,case["relative_alpha_inverse_mismatch_at_M_s"])) > .19
    for row in taken("closure_results.json")["flux_box"]["rows"]:
        assert row["n_full_rank_under_cap"] == 0


def test_flux_rank_in_small_box():
    f, h = [0]*8, [0]*8
    assert exact_hessian_rank(f,h,7) == 0
    assert not any(flux_constraints(f,h,7))
    small = search_flux_box(bound=3)
    assert all(r["n_full_rank_under_cap"] == 0 for r in small["rows"])


def test_rational_trace_and_helicity_selection():
    assert tuple(forward_matter_trace(j) for j in range(3)) == (
        Fraction(1,240), Fraction(1,80), Fraction(1,20))
    assert tuple(matter_weight(4,j) for j in range(4)) == (
        Fraction(1,2240), Fraction(2,1575), Fraction(1,252), Fraction(2,49))
    for j in (0,1,2,3):
        assert not any(matter_weight(j,m) for m in range(4))
    assert matter_weight(5,0) == 0
    assert optical_cut(2,1,.01,.01,SPECTRA["SM"])["rho_4"] == 0
    assert optical_cut(3,1,.01,.01,SPECTRA["SM"])["rho_0"] == 0
    assert optical_cut(4,1,.01,.01,SPECTRA["SM"])["rho_all_plus"] == 0
    assert all_plus_coefficient(SPECTRA["SM"]) == Fraction(1,4)
    assert all_plus_coefficient(SPECTRA["MSSM_SUGRA"]) == 0


@pytest.mark.parametrize("m",range(4))
def test_matter_cut_from_independent_amplitude(m):
    sp = Spectrum(*(int(i==m) for i in range(4)))
    for j in (4,5,6):
        def integrand(x):
            rho = -stripped_mhv_parts(-x+1e-30j,x-1,1.,.01,sp)[2].imag
            return x**8 * eval_jacobi(j-4,0,8,2*x-1) * rho/2
        numeric = quad(integrand,0,1,epsabs=2e-10)[0]
        assert numeric == pytest.approx(float(matter_weight(j,m)),abs=2e-9)
    assert abs(stripped_mhv_parts(1+1e-20j,-.35,1.,.01,sp)[2].imag) < 1e-14


def test_graviton_cut_and_interference():
    gr = SPECTRA["GR"]
    e = .01
    phase = log(1/e**2)
    for j in (0,2,4,6,8):
        def integrand(x):
            return (eval_legendre(j,2*x-1)-1)*(log(x/e**2)/x+log((1-x)/e**2)/(1-x))
        expected = optical_cut(j,1.,1.,e,gr)
        a0 = quad(integrand,0,1,epsabs=1e-8)[0]/2+phase**2/2
        assert a0 == pytest.approx(expected["rho_0"],abs=1e-9)
    for j in (4,5,6,8,10):
        def integrand(x):
            q = 1-x
            ang = x**8 * eval_jacobi(j-4,0,8,2*x-1)
            soft = (ang-1)*log(q/e**2)/q+ang*log(x/e**2)/x
            hard = stripped_mhv_parts(-x+1e-30j,-q,1.,e,gr)[1].imag
            return soft-ang*hard
        a4 = quad(integrand,0,1,epsabs=1e-8)[0]/2+phase**2/4
        expected = optical_cut(j,1.,1.,e,gr)
        assert a4 == pytest.approx(expected["rho_4"],abs=1e-9)
        assert expected["gr_opposite_phase_interference_finite"][1] < 0


def test_arcs_recover_eh_and_finite_reference_dictionary():
    q, q0 = .36, .0001
    s,w = arc_coordinates(q,48)
    f,wf = arc_coordinates(q0,48)
    intg = lambda x: np.sum(x).real
    eh = 1/(s*q*(s-q))
    assert intg(w*s*s/(s-q)*eh) == pytest.approx(1/q,abs=1e-10)
    g2 = lambda s,p: s**2+p**2+(s-p)**2
    b2 = intg(w*s*s/(s-q)*g2(s,q))-q**3*intg(wf*g2(f,q0)/(f*(f-q)))
    assert b2 == pytest.approx(2*q**3*q0,abs=1e-10)
    assert intg(w*q*(s-q)/(s*s)) == pytest.approx(q,abs=1e-10)
    assert intg(wf*g2(f,q0)/f**3) == pytest.approx(2,abs=1e-10)


@pytest.mark.parametrize("r",[8,10])
def test_finite_transfer_arc_and_live_solver_control(r):
    base = wave12._build_ir_smeared_system(R=r)
    sys = finite_system(base)
    lam = (1.80e18/wave12.pc.M_PL_GEV)**2
    term = moments(sys,lam,SPECTRA["SM"],.01)
    fine = moments(sys,lam,SPECTRA["SM"],.01,order=64)
    assert max(np.max(np.abs(term[k]-fine[k])) for k in term) < 1e-8
    assert not np.any(term["matter"][3*(r+1):4*(r+1)])
    proxy,floors,_,_ = legacy._build_ir_rhs_and_floors(base,"SM_plus_GR",1.8e18,91.1876,lam)
    pure,pure_floors,_,_ = legacy._build_ir_rhs_and_floors(base,"Pure_GR",1.8e18,91.1876,lam)
    assert np.max(np.abs(proxy+floors[0]*base["v_g0"]-pure-pure_floors[0]*base["v_g0"])) < 1e-9
    rhs = sys["v_pole"]+sum(fine.values())
    assert solve(sys,sys["v_pole"],(3e-5,0),whiten=1.)["accepted"]
    for tol in (1e-8,3e-5):
        assert solve(base,proxy,(tol,0),lam,floors)["accepted"]
        assert solve(sys,rhs,(tol,0),lam,whiten=1.)["status"] == "PrimalInfeasible"


@pytest.mark.parametrize("r",[8,10])
def test_farkas_ball_data_agree_with_cone_problem(r):
    audit = audit_grid(r)
    saved = next(a for a in taken("control_results.json")["circuits"] if a["R"] == r)
    assert json.loads(json.dumps(audit,allow_nan=False)) == saved
    assert audit["positive_status"] in ("Solved","AlmostSolved")
    assert audit["support_count"] == 1564
    for name in ("reversed_absorptive_moment","cap_overshoot"):
        assert audit["cases"][name]["status"] == "PrimalInfeasible"


@pytest.mark.parametrize("filename,count",[
    ("track2.lean",20),("control_soundness.lean",4),("control_data.lean",6),
])
def test_offline_kernel(filename,count):
    assert LEAN.exists()
    version = subprocess.check_output([LEAN,"--version"],text=True,env=dict(os.environ,ELAN_OFFLINE="1"))
    assert "version 4.36.0" in version
    proc = subprocess.run([LEAN,HERE/filename],text=True,capture_output=True,
                          env=dict(os.environ,ELAN_OFFLINE="1"),check=False)
    log = proc.stdout+proc.stderr
    assert proc.returncode == 0, log
    assert "warning" not in log.lower() and "sorry" not in log.lower()
    assert "ofReduceBool" not in log
    assert log.count("axioms") == count, log
    for line in log.splitlines():
        if "depends on axioms:" in line:
            allowed = {"propext","Classical.choice","Quot.sound"}
            assert set(line.split("[")[1].split("]")[0].split(", ")) <= allowed


def test_figure_fonts_dpi_and_formats():
    font_bin = Path("/opt/homebrew/bin/pdffonts")
    for stem in ("fig1_higgs_doublets","fig2_optical_cut_weights"):
        path = HERE/"figures"/stem
        fonts = subprocess.check_output([font_bin,path.with_suffix(".pdf")],text=True).splitlines()[2:]
        assert fonts
        for line in fonts:
            assert line.split()[0].split("+")[-1] in {"ArialMT","Arial-BoldMT"}
            assert "Type 3" not in line
        svg = path.with_suffix(".svg").read_text()
        assert "$" not in svg and "Arial" in svg
        with Image.open(path.with_suffix(".png")) as png:
            assert png.info["dpi"] == pytest.approx((300,300),abs=.01)


def test_isolation_and_strict_payloads():
    storage = taken("loop_results.json")
    assert len(storage["runs"]) == 44
    assert not any(
        item["finite_transfer_one_loop"]["accepted"]
        for row in storage["runs"] for item in row["objectives"].values()
    )
    assert storage["physical_shifts"]["BridgeB_mass_ceiling_percent"] is None
    for file in HERE.glob("*.json"):
        json.dumps(json.loads(file.read_text()),allow_nan=False)
    with (HERE/"decisions.tsv").open() as f:
        assert len(list(csv.DictReader(f,delimiter="\t"))) >= 6
    banned = chr(111)+chr(114)+chr(120)
    for f in HERE.rglob("*"):
        if f.suffix in (".py",".sh",".lean",".json",".md",".tsv",".svg"):
            assert banned not in f.read_text().lower(), f
    root = EXPLORATORY.parent
    modified = subprocess.check_output(["git","diff","--name-only",BASELINE],cwd=root,text=True)
    untracked = subprocess.check_output(["git","ls-files","--others","--exclude-standard"],cwd=root,text=True)
    for path in (modified+untracked).splitlines():
        assert path.startswith(f"exploratory/{HERE.name}/"),path
    assert not re.search(r"\b(?:NaN|Infinity)\b",(HERE/"loop_results.json").read_text())
