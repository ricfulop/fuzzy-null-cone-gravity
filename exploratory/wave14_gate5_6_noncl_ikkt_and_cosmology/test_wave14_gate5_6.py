"""Offline controls and recorded gate decisions."""

from hashlib import sha256
import json
from pathlib import Path
import re
import shutil
import subprocess

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.linalg import lu_factor
from scipy.stats import qmc

import contours as ikkt
import cosmology as cosmo
import dataset_loaders as data
import messengers as mm

HERE = Path(__file__).resolve().parent


def load(name):
    return json.loads((HERE/name).read_text())


def test_ikkt_finite_Pfaffian_and_full_saddles():
    m = ikkt.Model(3, signature="L")
    rng = np.random.default_rng(39)
    x = rng.normal(0., .4, (10, 8))*ikkt.TILT[:, None]
    f = m.fermion(x)
    assert np.max(abs(f+f.T)) < 1e-14
    phase, mag = m.weight(f)
    lu, pivots = lu_factor(f)
    diag = np.diag(lu)
    parity = (-1)**int(np.count_nonzero(pivots != np.arange(len(pivots))))
    det_phase = parity*np.prod(diag/abs(diag))
    assert abs(phase**2-det_phase) < 1e-12
    assert abs(2*mag-np.log(abs(diag)).sum()) < 1e-11
    for saddle in ikkt.saddles()["saddles"]:
        assert saddle["full_gradient_rms"] < 1e-10
        assert saddle["max_commutator_frobenius"] > 1.
        assert saddle["hessian_near_zero_count_1e_7"] == 33


def test_pole_free_su2_and_su3_gate():
    u = qmc.Sobol(3, scramble=True, seed=86).random_base2(15)
    d, n = ikkt.spectral_su2(u)
    assert abs((n.sum()/d.sum()).real-.05383630) < .0005
    result = load("ikkt_results.json")
    assert abs(result["su2"]["reference"]["x0sq"]["re"]-.05383630) < 5e-9
    assert result["su2"]["quadrature_comparison"]["passes"]
    assert result["su3_spectral"]["12"]["phase_adjusted_raw_ess"] < 16
    assert result["su3_spectral"]["12"]["max_48_vs_96_radial_relative_change"] < 1e-8
    assert any(t["pareto_preferred"] for row in result["hmc"]["3"].values() for t in row["physical_log_drift_tails"])
    assert result["gate_5a"]["verdict"] == "hold"
    assert result["gate_5a"]["gpu_usd"] == 0


def test_su3_radial_rule_against_independent_quadrature():
    for a, b in ((1.2 + .15j, .4), (1.3 - 1.2j, 1.1), (2.2 + .3j, .001)):
        offset, den, first = ikkt.radial(1., a, b, 72, 96)

        def weight(u):
            return np.exp(71*np.log(u)-a*u-b*u*u-offset)

        def moment(p):
            return quad(lambda u: (u**p*weight(u)).real, 0., 180., epsabs=1e-10)[0] + 1j*quad(
                lambda u: (u**p*weight(u)).imag, 0., 180., epsabs=1e-10)[0]

        assert np.isclose(den, moment(0), rtol=1e-9, atol=1e-10)
        assert np.isclose(first, moment(1), rtol=1e-9, atol=1e-10)
        assert np.isclose(a*first + 2*b*moment(2), 72*den, rtol=1e-9, atol=1e-9)


def test_linear_contour_damping_and_jacobian():
    for lam in np.linspace(0, 1, 11):
        tilt = np.exp(1j*np.angle(ikkt.TILT)*lam)
        assert np.all((tilt**2).real > 0)
        assert ((1-1j)*tilt[1]**4).real >= 1-1e-14
        assert ((1+1j)*(tilt[0]*tilt[1])**2).real >= 1-1e-14
        assert np.isclose(abs(np.prod(tilt)**8), 1.)


def test_thawing_continuity_stability_and_early_limit():
    a = np.geomspace(1/1101, 1., 150)
    om, rad, amp = .31, 9e-5, .4
    w, f = cosmo.dark_energy(a, rad/om, 2, amp, 0.)
    assert np.all(np.diff(w) > 0.)
    assert w[0]+1 < 1e-9 and np.isclose(w[-1], -.6)
    assert np.all((1+w)*f > 0)   # canonical kinetic energy 2 K / rho_0
    assert np.all((1-w)*f > 0)
    assert cosmo.expansion(a[0], om, rad, 2, amp, 0.)[3] < 1e-8
    h = 1e-5
    derivative = (np.log(cosmo.dark_energy(a*np.exp(h), rad/om, 2, amp, 0.)[1])
                  - np.log(cosmo.dark_energy(a*np.exp(-h), rad/om, 2, amp, 0.)[1]))/(2*h)
    assert max(abs(derivative+3*(1+w))) < 1e-8


def test_growth_and_distance_independent_solver():
    p = (.31, 9e-5, 2, .42, 0.)
    zs = np.array([0., .38, .51, .61, 2.])
    def rhs(n, vals):
        _, w, m, _ = cosmo.expansion(np.exp(n), *p)
        d, v = vals
        return v, 1.5*m*d-(.5-1.5*w)*v

    sol = solve_ivp(rhs, (np.log(.01), 0.), (.01+(2/3)*p[1]/p[0], .01),
                    method="DOP853", rtol=1e-12, atol=1e-12, dense_output=True)
    assert sol.success
    ref = sol.sol(-np.log1p(zs))[1]/sol.y[0, -1]
    assert max(abs(ref-cosmo.growth(zs, *p, 192))) < 1e-5
    for z in (0.1, 2.3, 1089.):
        d = quad(lambda x: 1/np.sqrt(cosmo.expansion(1/(1+x), *p)[0]), 0., z, epsabs=1e-10)[0]
        assert abs(d-cosmo.comoving_distance(z, *p)) < 1e-9


def test_hardened_inputs():
    provenance = {
        "dataset_loaders.py": "4ede505d00e259e1c1dc48a2d49700430d796a4cf72aa319fdd5034a813051b6",
        "datasets_manifest.json": "7a7e32710119e9c462268d6f397c5e9c2a752af4869859a6a815369598b0af9c",
    }
    for name, digest in provenance.items():
        assert sha256((HERE/name).read_bytes()).hexdigest() == digest
    files = data.load_manifest()["files"]
    assert len(files) == 27
    for key in files:
        assert data.verified_path(key).is_file()
    assert data.load_desi_dr2_bao()["cov"].shape == (13, 13)
    assert data.load_desi_dr1_bao()["cov"].shape == (12, 12)
    sdss = data.load_sdss_dr12_fs8()
    mask = np.array(sdss["tags"]) == "f_sigma8"
    assert sdss["cov"].shape == (9, 9)
    assert np.all(np.linalg.eigvalsh(sdss["cov"][np.ix_(mask, mask)]) > 0.)
    assert sum(len(x) for x in data.load_planck_pr3_spectra().values()) == 215


def test_campaign_likelihood_and_result_integrity():
    result = load("cosmology_results.json")
    assert result["manifest_files_verified"] == 27
    assert len(result["groups"]) == 4
    for fits in result["groups"].values():
        assert set(fits) == set(cosmo.MODELS)
        assert fits["thawing"]["chi2"] <= fits["LambdaCDM"]["chi2"] + 1e-4
        assert fits["thawing"]["Omega_DE_at_recombination"] < 1e-8
        for model, row in fits.items():
            assert row["ensembles"] == 2 and row["steps"] >= 3000
            assert max(row["split_ensemble_mean_rhat"]) < 1.08
            assert row["max_sn_delta_chi2"] < 1e-4
            assert row["max_growth_delta_chi2"] < 1e-4
            assert abs(sum(row["components"].values())-row["chi2"]) < 1e-8
            assert row["aic"] == row["chi2"]+2*row["n_parameters_including_sn_intercept"]
            for k in ("chi2", "aic", "bic"):
                assert row["delta_vs"]["CPL"][k] == row[k]-fits["CPL"][k]


def test_euclid_joint_forecast():
    result = load("euclid_forecast.json")
    assert result["layout"] == ["D_M_over_rd", "D_H_over_rd", "f_sigma8"]
    assert len(result["likelihood_cases"]) == 12
    for row in result["likelihood_cases"].values():
        covariance = np.array(row["covariance"])
        assert row["draws"] == 6400
        assert covariance.shape == (15, 15)
        assert min(np.linalg.eigvalsh(covariance)) > -1e-12
        assert np.all(np.diag(covariance) > 0)
        assert np.all(np.diff(row["mean"][:5]) > 0)
        assert np.all(np.diff(row["mean"][5:10]) < 0)


def test_verified_echo_replay_inputs_and_contracting_response():
    assert set(mm.verified_supplement()) == set(mm.EVENTS)
    for spin in (.7, .82, .83, .95):
        assert max(abs(mm.passive_response(np.linspace(-3, 3, 2000), spin))) <= mm.WALL_GAIN
        assert mm.echo_delay(80., .15, spin) > 0
    result = load("messenger_results.json")
    assert result["forecasts"]["CMB_S4_design_benchmark"]["a3"] == 0
    assert result["absolute_reflectivity_constraint"] is None
    assert [row["spin"] for row in result["spin_controls"]["GW190519_153544"]] == [.79]
    assert [row["spin"] for row in result["spin_controls"]["GW200208_222617"]] == [.57, .97]
    assert all(row["template"]["grid_match"] >= .98
               for rows in result["spin_controls"].values() for row in rows)
    for event, row in result["events"].items():
        assert row["template"]["grid_match"] >= .98
        assert row["background_count"] >= 40 and 0 < row["empirical_p_nominal"] <= 1.
        waveform = np.genfromtxt(HERE/f"{event}_template.csv", delimiter=",")
        assert waveform.shape[1] == 3 and np.all(np.isfinite(waveform))


def test_lean_436_core_and_no_placeholders():
    lean = shutil.which("lean") or Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
    assert "version 4.36.0" in subprocess.check_output([lean, "--version"], text=True)
    path = HERE/"wave14_gate5_6.lean"
    assert re.search(r"\bsorry\b", path.read_text()) is None
    result = subprocess.run([lean, path], capture_output=True, text=True, check=True)
    assert "warning" not in (result.stdout+result.stderr).lower()
    assert len(result.stdout.splitlines()) == 4
    assert all(set(re.findall(r"\[(.*?)\]", line)[0].split(", ")) <=
               {"propext", "Classical.choice", "Quot.sound"}
               for line in result.stdout.splitlines() if "[" in line)


def test_arial_only_figures_and_package_token():
    for name in ("ikkt_contour_checks", "thawing_posterior"):
        pdf = HERE/"figures"/f"{name}.pdf"
        fonts = subprocess.check_output(["pdffonts", pdf], text=True).splitlines()[2:]
        assert fonts
        assert all(row.split()[0].split("+")[-1] in {"ArialMT", "Arial-BoldMT"} for row in fonts), fonts
        assert (HERE/"figures"/f"{name}.png").stat().st_size > 10000
    token = bytes((111, 114, 120))
    assert not [str(p.relative_to(HERE)) for p in HERE.rglob("*") if p.is_file() and token in p.read_bytes()]
