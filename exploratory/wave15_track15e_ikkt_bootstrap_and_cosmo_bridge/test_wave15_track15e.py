"""Replay controls for the IKKT, cosmology and causal-diamond deliverables."""

from fractions import Fraction
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import solve_ivp

import cosmology15 as cos
import diamond15 as diamond
import ikkt15 as ikkt
from common import GATE0, GATE56, HERE, digest, load_sources, repo
from make_figures import make
from pfaffian15 import P, pf_mod, run as pf_replay
from verify_lean import verify


@pytest.fixture(scope="session",autouse=True)
def source_hygiene():
    yield
    for path in HERE.rglob("*.pyc"):
        path.unlink()
    for path in sorted(HERE.rglob("__pycache__"),reverse=True):
        if not any(path.iterdir()):
            path.rmdir()


def result(name):
    return json.loads((HERE/name).read_text())


def test_lean_live():
    assert verify()==result("lean_verification.json")


def test_exact_pfaffian(tmp_path):
    matrix = np.array([[0,1,2,3],[-1,0,4,5],[-2,-4,0,6],[-3,-5,-6,0]])
    assert pf_mod(matrix)==(6-10+12)%P
    got = pf_replay(repo(),tmp_path)
    assert got==result("pfaffian_certificate.json")
    assert [x["phase_is_nonconstant"] for x in got["witnesses"]]==[False,False,True]
    a,b = [int(r["pfaffian"]) for r in got["euclidean_su3_signed_exact"]]
    assert a>0>b


def test_euclidean_positive_enclosure():
    row = result("ikkt_results.json")["euclidean_su2"][0]
    assert row["exact_ward_support_enclosure"]==["81/2300","27/20"]
    lo,hi = map(Fraction,row["exact_ward_support_enclosure"])
    x = ikkt.euclidean_quadrature(1.,44)
    assert lo<x<hi
    assert abs(x-row["normalized_trace_numerical"])<1e-9
    for item in row["sdp_relaxations"]:
        assert item["minimum"]["bound_candidate"]<=x+1e-6
        if item["maximum"]["bound_candidate"] is not None:
            assert x<=item["maximum"]["bound_candidate"]+1e-6


def test_lorentzian_reference_obstruction():
    ik = result("ikkt_results.json")
    row = ik["lorentzian_epsilon_equals_mass2_equals_one"]
    observed = complex(*row["quadrature_replay"]["x0sq"])
    assert abs(observed-(.0538362979-.0401134226j))<1e-6
    assert row["minimum_distance_to_real_moment"]>.04
    assert not row["ordinary_positive_gram_bounds_available"]
    assert all(x is None for x in ik["phase_full_bounds"].values())


def test_fixed_mass_damping_limit():
    result_limits = result("ikkt_limits.json")
    path = result_limits["lorentzian_damping_path"]
    assert result_limits["damping_one_difference_to_reference"]<1e-6
    assert path[-1]["epsilon_quartic_damping"]==0
    assert path[-1]["temporal"][1]<-.3
    assert max(x["temporal_rule_difference"] for x in path)<2e-6


def test_radial_deformation():
    args = (1.2+.35j,.4,72.,.31)
    a,b = [ikkt.reduced_radial(*args,96,s) for s in (False,True)]
    assert abs(a[1]*np.exp(a[0]-b[0])/b[1]-1)<1e-9
    out = result("ikkt_results.json")["su3_radial_benchmark"]
    assert abs(out["linear"]["phase_adjusted_ess"]-out["radial_bosonic_steepest"]["phase_adjusted_ess"])<1e-4
    assert out["linear"]["phase_adjusted_ess"]<100
    assert all(x["hit"] for x in out["flat_vs_suppressed_log_flow_near_origin"] if not x["metric_suppressed"])


def test_gate0_manifest():
    with load_sources(repo(),{GATE0:["dataset_loaders.py","datasets_manifest.json"]},
                      ["dataset_loaders"]) as (data,):
        got = result("cosmology_results.json")
        assert digest(Path(data.__file__))==got["loader_sha256"]
        assert digest(data.MANIFEST_PATH)==got["manifest_sha256"]
        assert len(data.load_manifest()["files"])==got["manifest_count"]==27
        for key in data.load_manifest()["files"]:
            assert data.verified_path(key).is_file()


def test_freezing_background_and_derivative():
    theta = np.array([.31,68.,.0224,.8,.12,3.])
    args = cos.background_args(theta,3)
    om,rad,_,f,_,gamma,_ = args
    de = 1-om-rad
    def rhs(x,v):
        return gamma*(v-de*(1-f))/np.sqrt(om*np.exp(3*x)+rad*np.exp(4*x)+v)
    ref = solve_ivp(rhs,[0.,7.1],[de],rtol=2e-11,atol=2e-12,dense_output=True)
    for x in (.01,.15,.9,3.5,7.):
        e,_,_,ode = cos.bg(x,*args)
        assert abs(float(ref.sol(x)[0])-e*ode)<2e-7
    log_step = 1e-4
    e,_,_,ode = cos.bg(log_step,*args)
    r = e*ode
    w_plus = gamma*(r-de*(1-f))/(3*np.sqrt(e)*r)
    assert w_plus>gamma*f/3>0
    assert cos.allowed(theta,3)
    assert not cos.allowed(np.array([.31,68.,.0224,.8,-.9,-.5]),4)


def test_freezing_sampling_coordinates():
    u = np.array([.4,.5,.6,.7,.23,.42])
    z = cos.freezing_coordinates(u)
    np.testing.assert_allclose(cos.freezing_coordinates(z,inverse=True),u,rtol=1e-13)
    step = np.eye(6)*1e-5
    jac = (cos.freezing_coordinates(u+step)-cos.freezing_coordinates(u-step))/(2e-5)
    assert abs(np.linalg.det(jac)-7.5/(2*np.log(16)))<1e-8


@pytest.mark.parametrize("model,theta", [
    (0,[.305,68.,.0224,.79]),
    (1,[.317,66.8,.0224,.79,-.77,-.78]),
    (2,[.315,66.7,.0226,.79,.146]),
])
def test_matched_gate6_background(model,theta):
    with load_sources(repo(),{GATE0:["dataset_loaders.py","datasets_manifest.json"],
                             GATE56:["cosmology.py"]},["cosmology"]) as (base,):
        om,h,_,_,*values = theta
        rad = cos.RADIATION/(h/100)**2
        p,q = (values+[0.,0.])[:2]
        args = cos.background_args(np.array(theta),model)
        z = np.array([.3,.55,.9,1.3,2.5,1090.])
        old = base.comoving_distance(z,om,rad,model,p,q)
        new = [cos.distance(x,args) for x in np.log1p(z)]
        np.testing.assert_allclose(old,new,rtol=3e-12)
        old_growth = base.growth(z[:-1],om,rad,model,p,q,192)
        np.testing.assert_allclose(old_growth,cos.growth(z[:-1],args),rtol=3e-10)


def test_both_likelihood_cases_and_forecast():
    fits = result("cosmology_results.json")["groups"]
    forecasts = result("euclid_forecast.json")
    assert set(fits)=={"DR2 DES-SN5YR","DR2 Pantheon+"}
    for key,group in fits.items():
        assert set(group)==set(cos.MODELS)
        assert group["freezing"]["delta_vs_LambdaCDM"]["chi2"]<=1e-4
        assert group["CPL"]["chi2"]<group["thawing"]["chi2"]<group["LambdaCDM"]["chi2"]
        for model,row in group.items():
            d = row["diagnostics"]
            for check in (d,d["log_likelihood"]):
                assert len(check["tau_per_ensemble"])==4
                assert check["rhat_max"]<=1.02
                assert min(check["min_steps_over_tau_per_ensemble"])>=50
            assert d["converged"]
            assert abs(row["dense_SN_chi2_correction"])<1e-8
            assert len(row["log_evidence_per_ensemble"])==4
            f = forecasts["likelihood_cases"][key+" "+model]
            assert len(f["mean"])==15
            cov = np.asarray(f["covariance"])
            np.testing.assert_allclose(cov,cov.T,atol=1e-12)
            assert np.linalg.eigvalsh(cov)[0]>-1e-11


def test_diamond_ordinary_and_boosted():
    got = result("diamond_results.json")
    x = got["intersection"]
    assert x["projector_idempotence_max"]==0
    assert max(x["optical_relative_residual"])<1e-11
    assert all(r["W3_R_plus_flux_minus_continuum"]=="0" for r in x["ward"]["rows"])
    assert x["krein_quotient_gram_min"]>0
    assert x["rotation_preserving"]["restricted_Gibbs_trace_distance"]<1e-12
    assert x["mixed_band_negative_control"]["restricted_Gibbs_trace_distance"]>1e-3
    boosted = got["boost"]
    assert boosted["kept_state"]==diamond.boost(1.)
    assert {row["casimir_projected_weight"] for row in boosted["kept_state"]}=={1}
    assert {row["casimir_projected_weight"] for row in boosted["rejected_state"]}=={0}
    assert all(r["same_R8_cone_from_casimir_mask"] for r in boosted["tree_masks"])
    assert boosted["kept_state"][-1]["equal_time_lab_orbital_l_le_2_weight"]<.8


def test_diamond_tree_and_kerr():
    got = result("diamond_results.json")
    scan = {row["b_D"]:row for row in got["tree"]["rows"]}
    assert scan[40]["physical_phase1"]["rel_distance"]>1e-4
    assert scan[45]["physical_phase1"]["rel_distance"]<=1e-6
    assert scan[45]["inverted_phase1"]["rel_distance"]>=1e-4
    for row,key in [(scan[40],"physical_exact_farkas"),(scan[45],"inverted_exact_farkas")]:
        cert = row[key]
        assert cert["certified_binary64_input_cone"]
        assert Fraction(cert["exact_pole_plus_slack"])<0
        assert all(Fraction(cert[k])>=0 for k in
                   ("scalar_min","block_diagonal_min","block_four_determinant_min"))
    assert not got["kerr"]["unique_R"]
    for case in got["kerr"]["cases"]:
        responses = case["responses"]
        assert len({r["modulus_at_220"] for r in responses[:3]})==3
        assert abs(responses[1]["modulus_at_220"]-responses[3]["modulus_at_220"])<1e-15
        assert responses[1]["phase_at_220"]!=responses[3]["phase_at_220"]


def test_kerr_pipeline_replay():
    out = result("kerr_exterior_replay.json")
    coarse,fine = out["cases"]
    for item in (coarse,fine):
        arms = item["arms"]
        assert arms[0]["strain_segment_norm"]==0
        assert arms[1]["strain_segment_norm"]>0
        assert arms[2]["strain_segment_norm"]!=arms[1]["strain_segment_norm"]
        assert arms[3]["peak_time_M"]>arms[1]["peak_time_M"]+4
    assert abs(coarse["arms"][1]["strain_segment_norm"]/fine["arms"][1]["strain_segment_norm"]-1)<.1


def test_cpl_calibration_and_forecast_vectors():
    c = result("cosmology_results.json")["groups"]
    f = result("euclid_forecast.json")
    p = result("phantom_calibration.json")["groups"]
    for name,values in c.items():
        assert abs(p[name]["observed_delta_chi2"]-values["CPL"]["phantom"]["nested_delta_chi2"])<1e-8
        assert p[name]["optimizer_failures"]+p[name]["replicates_completed"]==384
        assert 0<p[name]["p_plus_one"]<=p[name]["upper_if_all_failed_exceed"]
        mean = np.asarray(f["likelihood_cases"][name+" CPL"]["mean"])
        anchor = np.asarray(f["likelihood_cases"][name+" LambdaCDM"]["mean"])
        np.testing.assert_allclose(mean-anchor,f["mean_shifts_from_LambdaCDM"][name]["CPL"])


def test_figure_fonts_and_text_only(tmp_path):
    for name in ("ikkt_results.json","diamond_results.json","cosmology_results.json"):
        (tmp_path/name).write_bytes((HERE/name).read_bytes())
    make(tmp_path)
    assert json.loads((tmp_path/"figures_manifest.json").read_text())==result("figures_manifest.json")
    token = bytes((111,114,120))
    for path in HERE.rglob("*"):
        if path.is_file() and path.suffix!=".pyc":
            source = path.read_bytes()
            source.decode("utf-8")
            assert token not in source.lower()
            assert b"\0" not in source
