"""Tree-level KLT matching and live AMD-01 scoring for the R3 evidence packet."""

from decimal import Decimal, localcontext
from hashlib import sha256
import json
from pathlib import Path
from types import ModuleType

import mpmath

import a13


HERE = Path(__file__).resolve().parent
EXPLORATORY = HERE.parents[1] / "exploratory"
GATE = EXPLORATORY / "wave43_w26_1r2_uv_gate_patch" / "uv_eft_gate.py"
ACCEPTANCE = EXPLORATORY / "wave48_unified_eikonal_horizon_bridge" / "inputs" / "amd01_acceptance.json"
MASS_EXPONENTS = {
    "g_2": (2, 2), "f_2": (2, 2), "g_3": (4, 0), "beta": (2, 0), "c_R2": (0, 0),
    "c_hpsi": (6, 2), "c_R2F2": (6, 2), "c_hh": (2, 2), "c_4psi": (2, 2),
}
MOMENT_POWERS = (3, 5, 6)
CONVENTIONS = {
    "g_2": "The local photon helicity-preserving s^2 term equals c_eh, zero for the pure KLT dressing.",
    "f_2": "The local all-like-helicity photon contact of degree two is absent.",
    "g_3": "The gate's graviton flip R^3 coefficient is absent in the KLT tree. The degree-three photon contact also vanishes.",
    "beta": "The Weyl-photon-photon cubic deformation is absent since the dressing preserves the field-theory residues.",
    "c_R2": "Zero in the strict on-shell flat-space tree ansatz, which contains no curvature-squared deformation.",
    "c_hpsi": "Degree-four opposite-helicity hh to psi-pair contact in the normalized mixed tensor, with magnitude g0.",
    "c_R2F2": "Degree-four opposite-helicity hh to photon-pair contact in the normalized mixed tensor, with magnitude g0.",
    "c_hh": "The local degree-two pure-graviton contact vanishes. Its KLT correction starts at degree four.",
    "c_4psi": "The local degree-two four-fermion contact vanishes. Its KLT correction starts at degree four.",
}


def bump_moments(dps):
    """Integrate the same normalized bump as amplitudes.rule without binary64 nodes."""
    mp = mpmath.mp.clone()
    mp.dps = dps
    mid, half = mp.mpf("1.75"), mp.mpf("0.75")
    panels = [mp.mpf(x) for x in ("-1", "-.9", "-.5", "0", ".5", ".9", "1")]

    def integral(power):
        def integrand(x):
            if abs(x) >= 1:
                return mp.zero
            return mp.exp(-1 / (1 - x*x)) / (mid + half*x)**power

        return mp.quad(integrand, panels)

    normalization = integral(0)
    moments = {p: Decimal(mp.nstr(integral(p) / normalization, dps)) for p in MOMENT_POWERS}
    zeta = {p: Decimal(mp.nstr(mp.zeta(p), dps)) for p in (3, 5)}
    return moments, zeta


def wilson_coefficients():
    r"""Match at fixed nonzero angle after subtracting the undressed field-theory amplitude.

    Log VS has only the odd power sums (the linear sum is zero). At degrees
    three and five, the sums are 3stu and (5/2)stu*(s^2+t^2+u^2).
    Exponentiating gives the degree-six term from half the square of degree
    three. In units of M, the ansatz uses M_FT = P_4/(stu) times M^2/M_P^2.
    Under a common rescaling of the invariants, P_4 has degree four for
    all three spins. The tree-subtracted amplitude therefore starts at
    degree four, including in the finite-angle photon and fermion channels.

    Use the unit-normalized mixed tree structures of the lane's
    opposite-helicity block, (-t)(-u)^3 and (-t)^(3/2)(-u)^(5/2).
    Dividing the leading local term by each of these tensors gives g0.
    The gate uses the absolute values of these mixed coefficients.
    """
    coarse, _ = bump_moments(65)
    moments, zeta = bump_moments(84)
    with localcontext() as ctx:
        ctx.prec = 64
        g0 = 2 * zeta[3] * moments[3]
        # Wave 49 convention uses (s^2+t^2+u^2)/2, equal to s^2 at t=0.
        g2 = 2 * zeta[5] * moments[5]
        g3 = 2 * zeta[3] ** 2 * moments[6]
        half_g2 = g2 / 2
        max_drift = max(abs(moments[p] - coarse[p]) / moments[p] for p in MOMENT_POWERS)
        if max_drift > Decimal("1e-50"):
            raise ArithmeticError("Inverse tension moments did not converge")

    values = dict.fromkeys(MASS_EXPONENTS, Decimal(0))
    values["c_hpsi"] = g0
    values["c_R2F2"] = g0
    klt = {"g0": g0, "g2": g2, "g3": g3, "c_eh": values["g_2"], "c_4psi": values["c_4psi"]}
    with localcontext() as ctx:
        # The lane rule uses binary64 Legendre nodes, so compare it at that precision.
        from amplitudes import rule

        ctx.prec = 64
        nodes = rule(96)
        lane_drift = max(abs(sum(w / t**p for t, w in nodes) - moments[p]) / moments[p] for p in MOMENT_POWERS)
        if lane_drift > Decimal("1e-12"):
            raise ArithmeticError("High precision moments disagree with the lane bump rule")

    wave49_values = dict.fromkeys(MASS_EXPONENTS, "0")
    wave49_values.update(g_2="2", c_hpsi=str(g0), c_4psi="1")
    diagnostics = {
        "moments": {str(p): str(moments[p]) for p in MOMENT_POWERS},
        "moment_max_relative_precision_drift": str(max_drift),
        "moment_max_relative_drift_from_rule_96": str(lane_drift),
        "coefficient_of_stu_times_full_sum_of_squares": str(half_g2),
        "g2_basis": "stu*(s^2+t^2+u^2)/2",
        "wilson_mapping": CONVENTIONS,
        "wave49_gate_vector_in_same_basis": wave49_values,
        "wave49_changes": (
            "Remove Wave 49's independent photon and fermion degree-two contacts. Retain its unit-normalized "
            "hh to fermion-pair matching and also match the hh to photon-pair degree-four mixed tensor. "
            "The nonzero mixed entries describe on-shell amplitude coefficients in this tree ansatz. "
            "The gate does not determine an off-shell operator basis or the full EFT spectrum."
        ),
    }
    return values, klt, diagnostics


def load_live_gate(h3):
    accepted = json.loads(ACCEPTANCE.read_bytes())
    source = GATE.read_bytes()
    gate_digest = sha256(source).hexdigest()
    bounds_digest = sha256((GATE.parent / "results" / "gate_bounds.json").read_bytes()).hexdigest()
    if gate_digest != h3["gate_sha256"] or bounds_digest != h3["bounds_sha256"]:
        raise ValueError("Live gate source or bounds SHA-256 mismatch")
    if (accepted["amendment_id"], accepted["status"], accepted["bounds_sha256"]) != ("AMD-01", "ACCEPTED", bounds_digest):
        raise ValueError("AMD-01 acceptance record mismatch")

    # Execute the same bytes that were hashed, without creating a bytecode cache.
    uv = ModuleType("h3_live_uv_gate")
    uv.__file__ = str(GATE)
    exec(compile(source, str(GATE), "exec"), uv.__dict__)
    bounds = uv.load_certified_bounds()
    return uv, bounds, {"gate_sha256": gate_digest, "bounds_sha256": bounds["sha256"], "acceptance": "AMD-01"}


def score_rung(uv, bounds, label, mass_gev, mp_gev, values, conventions):
    units = {}
    for unit in conventions:
        with localcontext() as ctx:
            ctx.prec = 64
            coefficients = {}
            for name, (m, g) in MASS_EXPONENTS.items():
                value = values[name]
                if unit == "physical_GeV":
                    value /= Decimal(mass_gev)**m * Decimal(mp_gev)**g
                coefficients[name] = format(value, ".51E") if value else "0"
        params = dict(coefficients, units=unit, M_s=str(mass_gev), M_KK=str(mass_gev), M_P_GeV=str(mp_gev),
                      m_IR_over_M="1/1000000")
        score = uv.evaluate_uv_vacuum(params, bounds=bounds)
        entry = {key: score[key] for key in (
            "status", "validation_errors", "single_channel_margins", "coupled_multichannel_margins",
            "failed_bounds", "undecided_bounds",
        )}
        entry["parameters"] = params
        for key in ("min_single_channel_margin", "min_coupled_margin", "dimensionless_couplings"):
            if key in score:
                entry[key] = score[key]
        if "min_single_channel_margin" in entry:
            entry["min_margin"] = min(entry["min_single_channel_margin"], entry["min_coupled_margin"])
        units[unit] = entry
    return {"label": label, "mass_gev": mass_gev, "units": units}


def run():
    design = json.loads((HERE / "design_gate.json").read_bytes())
    h3 = design["h3"]
    values, klt, matching = wilson_coefficients()
    uv, bounds, gate = load_live_gate(h3)
    mp = int(design["scale"]["MP_GeV"])
    gate["rungs"] = [score_rung(uv, bounds, label, mass, mp, values, h3["units"]) for label, mass in h3["rungs"]]
    comparison, scale_diagnostics = a13.run(design)
    return {
        "wilson": {"values": {k: str(v) for k, v in values.items()}, "klt": {k: str(v) for k, v in klt.items()}},
        "gate": gate,
        "a13": comparison,
        "diagnostics": {"matching": matching, "a13": scale_diagnostics},
    }


if __name__ == "__main__":
    output = HERE / "results" / "dev" / "eft_r3.json"
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(run(), indent=2, allow_nan=False) + "\n")
