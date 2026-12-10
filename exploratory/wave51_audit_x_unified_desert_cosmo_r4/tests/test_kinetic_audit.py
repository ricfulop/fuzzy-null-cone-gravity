"""Fast checks of kinetic_audit.py (probe C kinetic sector) and of its archived outputs."""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy import integrate, special

LANE = Path(__file__).resolve().parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import kinetic_audit as ka  # noqa: E402

MEASUREMENT_KEYS = {
    "I_lepto_scenarios_solved": int,
    "C_lepto_max_sigma_offset": float,
    "C_lepto_max_rel_spread": float,
    "C_lepto_max_rel_err_eta": float,
    "C_gstar_max_rel_err": float,
    "C_gauge_min_rate_over_H_total": float,
    "C_gauge_max_rel_err": float,
    "C_neff_3gen_worst_case": float,
    "C_neff_max_rel_err_tfrag": float,
    "C_neff_gated_over_physical": float,
}


def test_gstar_relativistic_and_light_limits():
    hot = ka.gstar_exact(1.0e22)
    full = ka.G_LIGHT + 1 + 1 + 4 + 4 + 7.0 / 8.0 * (24 + 48)
    assert abs(hot["g_rho"] - full) < 1e-8 and abs(hot["g_s"] - full) < 1e-8
    assert abs(ka.G_SM - 106.75) < 1e-12
    cold = ka.gstar_exact(1.0e3)
    assert abs(cold["g_rho"] - ka.G_LIGHT) < 1e-12 and abs(cold["dgs_dlnT"]) < 1e-12


def test_entropy_derivative_identity_matches_finite_difference():
    temp, h = 3.0e8, 1.0e-4
    gp = ka.gstar_exact(temp * math.exp(h))["g_s"]
    gm = ka.gstar_exact(temp * math.exp(-h))["g_s"]
    assert abs((gp - gm) / (2 * h) / ka.gstar_exact(temp)["dgs_dlnT"] - 1.0) < 1e-6


def test_species_thermo_nonrelativistic_bessel_limit():
    z = 20.0
    rho, pres, _ = ka.species_thermo(z, +1)
    k1, k2 = special.kv(1, z), special.kv(2, z)
    assert abs(rho / ((3 * z * z * k2 + z ** 3 * k1) / (2 * math.pi ** 2)) - 1.0) < 1e-8
    assert abs(pres / (z * z * k2 / (2 * math.pi ** 2)) - 1.0) < 1e-8


def test_b_moments_closed_forms_match_quadrature():
    for beta in (0.31, 0.5, 0.9, 0.999):
        w = 1 - beta * beta

        def bfun(c, p):
            q = 1 - beta * beta * c * c
            return c ** p * (1 - 2 * w / q + 2 * w * w / (q * q))

        i0 = integrate.quad(bfun, -1, 1, args=(0,), epsabs=0, epsrel=1e-12, limit=200)[0]
        i2 = integrate.quad(bfun, -1, 1, args=(2,), epsabs=0, epsrel=1e-12, limit=200)[0]
        c0, c2 = ka.b_moments(beta)
        assert abs(c0 / i0 - 1) < 1e-9 and abs(c2 / i2 - 1) < 1e-9


def test_sigma_hat_threshold_is_scalar_doublet_s_wave():
    x = 4.0 / (1.0 - 1e-8)
    beta = math.sqrt(1 - 4 / x)
    g2, gy = ka.G2, ka.GY
    swave = (3 * g2 ** 4 + 6 * g2 ** 2 * gy ** 2 + gy ** 4) / (16 * math.pi)
    assert abs(ka.sigma_hat(x) / beta / swave - 1) < 1e-6


def test_gamma_high_temperature_scaling():
    a = ka.gamma_ann_scaled(1e-5) - 2e-5 + 4 * math.log(1e-5)
    b = ka.gamma_ann_scaled(2e-5) - 4e-5 + 4 * math.log(2e-5)
    assert abs(a - b) < 1e-4


def test_cp_asymmetry_and_branching():
    dc = ka.decay_constants(ka.SIN_DELTA_AUDITED)
    assert abs(dc["branch"] - 1e-8 / (1e-8 + 3 * 0.0015 ** 2)) < 1e-15
    assert abs(dc["epsilon"] / ka.KIN_R4["coherent_equilibrium_Phi1"]["epsilon_at_sin_delta"] - 1) < 1e-12


def test_two_integrators_agree_on_a_short_history():
    gtab = ka.GstarTable(n=181)
    gam = ka.GammaTable(n=241)
    res = ka.solve_history(gtab, gam, ka.SIN_DELTA_AUDITED, 2.0, 1.0, h_target=4.0e-3)
    assert res["radau_ln_z"]["ok"] and res["lobatto_iiic"]["ok"]
    assert res["rel_eta_between_integrators"] < 1e-7
    assert res["rel_neff_between_integrators"] < 1e-7
    # eta is linear in sin(delta)
    res2 = ka.solve_history(gtab, gam, 2 * ka.SIN_DELTA_AUDITED, 2.0, 1.0, h_target=4.0e-3)
    assert abs(res2["radau_ln_z"]["eta_B"] / res["radau_ln_z"]["eta_B"] - 2) < 1e-7


def test_nu_r_decoupling_is_far_below_mphi1():
    t_dec = ka.decoupling_temperature()
    assert 1.0e7 < t_dec < 4.0e7
    rates = ka.nu_r_rate_per_particle(t_dec)
    h = ka.hubble_rad(t_dec, include_nu_r=True)
    assert abs(rates["total"] / h - 1) < 1e-9
    assert abs(ka.dneff_3gen_fd(t_dec) / ka.dneff_3gen_fd(None) - 1) < 5e-3


def test_part_file_schema_and_types():
    text = ka.OUT_PART.read_text()
    part = json.loads(text)
    assert text == ka.canonical_json(part)
    assert part["schema"] == 1 and part["baseline"] == ka.BASELINE and part["producer"] == "kinetic_audit.py"
    meas = part["measurements"]
    assert set(meas) == set(MEASUREMENT_KEYS)
    for key, typ in MEASUREMENT_KEYS.items():
        val = meas[key]
        assert type(val) is typ, key
        assert math.isfinite(float(val)), key
    assert 0 <= meas["I_lepto_scenarios_solved"] <= 4


def test_subs_file_schema():
    text = ka.OUT_SUBS.read_text()
    subs = json.loads(text)
    assert text == ka.canonical_json(subs)
    assert subs["schema"] == 1 and subs["set"] == "F2" and subs["baseline"] == ka.BASELINE
    assert subs["rehash"] == []
    paths = [tuple(e["path"]) for e in subs["edits"]]
    assert len(paths) == len(set(paths))
    for e in subs["edits"]:
        assert e["file"] == "results/evidence.json" and e["path"][0] == "kinetics"
        assert "phi1_state" not in e["path"] and "phi1_state_sha256" not in e["path"]
    vals = {tuple(e["path"]): e["value"] for e in subs["edits"]}
    sin_f2 = vals[("kinetics", "canonical_sin_delta")]
    for name in ("coherent_equilibrium_Phi1", "coherent_empty_Phi1", "fragmented_equilibrium_Phi1",
                 "fragmented_empty_Phi1"):
        assert vals[("kinetics", name, "sin_delta")] == sin_f2
        for slot in ("Radau", "LSODA"):
            eta = vals[("kinetics", name, slot, "eta_B")]
            assert abs(eta - 6.12e-10) <= 0.1 * 4e-12
    assert abs(vals[("kinetics", "coherent_equilibrium_Phi1", "Radau", "eta_B")] / 6.12e-10 - 1) < 1e-9


def test_hygiene_of_owned_files():
    banned = "".join(map(chr, (111, 114, 120)))
    owned = [LANE / "kinetic_audit.py", Path(__file__).resolve(), ka.OUT_PART, ka.OUT_SUBS]
    bad = ["/" + "Users" + "/", "/" + "private" + "/", "/" + "tmp" + "/", "/var" + "/folders", "ab0ae" + "252",
           "w26" + "-1"]
    for path in owned:
        rel = path.relative_to(LANE.parents[1]).as_posix().lower()
        raw = path.read_bytes().lower()
        assert banned not in rel
        assert banned.encode() not in raw
        for tok in bad:
            assert tok.lower().encode() not in raw, (path.name, tok)
    assert np.isfinite(ka.YIELD_TO_ETA)
