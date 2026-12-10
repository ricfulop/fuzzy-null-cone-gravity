from decimal import Decimal, localcontext
import json
import math
from pathlib import Path
import sys

import mpmath
import pytest


sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import a13
from eft_r3 import load_live_gate, run
from verdict import DESIGN, h3_flags


@pytest.fixture(scope="module")
def evidence():
    return json.loads(json.dumps(run(), allow_nan=False))


def test_smeared_gamma_series_through_degree_six(evidence):
    # Direct Gamma ratios on a nonforward ray, using the lane's independent bump rule.
    from amplitudes import rule

    mp = mpmath.mp.clone()
    mp.dps = 45
    with localcontext() as ctx:
        ctx.prec = 64
        nodes = [(mp.mpf(str(t)), mp.mpf(str(w))) for t, w in rule(96)]
    c = {k: mp.mpf(v) for k, v in evidence["wilson"]["klt"].items()}

    def error(lam):
        invariants = [mp.mpf(v) * lam for v in ("0.9", "-0.6", "-0.3")]
        stu = mp.fprod(invariants)
        sum_squares = mp.fsum(x*x for x in invariants)
        exact = mp.fsum(w * mp.expm1(mp.fsum(mp.loggamma(1 - x/t) - mp.loggamma(1 + x/t)
                                            for x in invariants)) for t, w in nodes)
        predicted = c["g0"]*stu + c["g2"]*stu*sum_squares/2 + c["g3"]*stu**2
        assert abs(exact - predicted) / abs(exact) < mp.mpf("1e-6")
        return abs(exact - predicted)

    assert float(error(mp.mpf("0.02")) / error(mp.mpf("0.01"))) == pytest.approx(2**7, rel=0.02)


def test_contact_degrees_and_amd01_covariance(evidence):
    h3 = DESIGN["h3"]
    values = {key: Decimal(text) for key, text in evidence["wilson"]["values"].items()}
    g0 = Decimal(evidence["wilson"]["klt"]["g0"])
    assert values["c_hpsi"] == values["c_R2F2"] == g0 > 0
    assert all(values[key] == 0 for key in set(values) - {"c_hpsi", "c_R2F2"})
    assert Decimal(evidence["wilson"]["klt"]["c_eh"]) == values["g_2"]
    assert Decimal(evidence["wilson"]["klt"]["c_4psi"]) == values["c_4psi"]
    gate = evidence["gate"]
    assert gate["bounds_sha256"] == h3["bounds_sha256"]
    assert gate["gate_sha256"] == h3["gate_sha256"]
    assert gate["acceptance"] == "AMD-01"
    for rung in gate["rungs"]:
        dim, gev = [rung["units"][unit] for unit in h3["units"]]
        assert dim["status"] == gev["status"]
        if rung["label"] in h3["rejected_rungs"]:
            assert dim["status"] == "FAIL_CLOSED_INVALID"
            assert dim["validation_errors"] == gev["validation_errors"] == ["weak_coupling_scope_violated:M_eff_ge_0.5_M_P"]
            assert "min_margin" not in dim and "min_margin" not in gev
        else:
            assert dim["status"] == "ADMISSIBLE"
            assert dim["dimensionless_couplings"] == gev["dimensionless_couplings"]
            assert dim["single_channel_margins"] == gev["single_channel_margins"]
            assert dim["coupled_multichannel_margins"] == gev["coupled_multichannel_margins"]
            assert dim["min_margin"] > 0


def test_gate_pin_fails_closed():
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        load_live_gate(dict(DESIGN["h3"], gate_sha256="0" * 64))


def test_pinned_species_and_eikonal_boundary_pass_frozen_reducer(evidence):
    card = a13.pinned_input("toe_parameter_card.json", DESIGN["card_sha256"])
    species = a13.pinned_input("species.json", DESIGN["species_sha256"])
    flags = h3_flags(evidence, {"canonical": card["Lambda_sp"]}, species)
    assert flags == {"wilson": True, "amd01": True, "a13": True}
    analysis = evidence["a13"]
    diagnostics = evidence["diagnostics"]["a13"]
    assert analysis["classification"] == "perturbative_species_bound"
    assert analysis["horizons"][-1]["energy_over_mp"] == pytest.approx(0.136274, abs=1e-6)
    assert 100.5 < diagnostics["alpha_star"] < 150.5
    assert diagnostics["alpha_star_probe_at_canonical_mass"]["two_delta"] < 0.04

    for probe, check in (
        (analysis["eikonal"], diagnostics["canonical_eikonal_diagnostics"]),
        (diagnostics["ceiling_mass_eikonal"]["probe"], diagnostics["ceiling_mass_eikonal"]["diagnostics"]),
    ):
        alpha = probe["boundary_alpha"]
        assert probe["boundary_energy_over_mp"] == pytest.approx(probe["mass_over_mp"] * math.sqrt(alpha))
        assert probe["boundary_energy_over_mp"] == pytest.approx(1.01, rel=0.01)
        assert check["two_delta_at_boundary"] == pytest.approx(1, abs=1e-10)
        assert check["switch_max_diagonal_difference_times_two"] < 1e-10
        assert check["boundary_alpha_momentum_order_256"] == pytest.approx(alpha, rel=1e-6)


@pytest.mark.parametrize(("boundary", "expected"), [(None, "unbracketed"), (0.1, "eikonal_artifact"),
                                                   (0.2, "perturbative_species_bound")])
def test_classification_boundary_cases(boundary, expected):
    assert a13.classify({"boundary_energy_over_mp": boundary}, 0.1) == expected
