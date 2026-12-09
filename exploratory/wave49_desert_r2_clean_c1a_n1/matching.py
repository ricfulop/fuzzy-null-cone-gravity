"""One-loop photon and Riemann-photon thresholds scored by the live AMD-01 gate."""
from decimal import Decimal, localcontext
from fractions import Fraction
from hashlib import sha256
import importlib.util
import json
import math
from pathlib import Path

import rge
from coefficients import literature_coefficients

HERE = Path(__file__).resolve().parent
MP = Fraction(int(rge.MP))
SMG = 3.29e15
BOUNDS_SHA = "eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1"
BOUNDARY = json.loads((HERE / "eft_boundary.json").read_text())
EH = literature_coefficients()
MATCH_KEYS = {"g_2": "g2", "f_2": "f2", "beta": "beta"}


def live_gate():
    name = "wave43_w26_1r2_uv_gate_patch"
    candidates = [HERE / "reference_gate" / "uv_eft_gate.py"]
    candidates += [p / "exploratory" / name / "uv_eft_gate.py" for p in HERE.parents]
    path = next((p for p in candidates if p.is_file()), None)
    if path is None:
        raise FileNotFoundError(f"Live AMD-01 implementation missing ({name})")
    spec = importlib.util.spec_from_file_location("amd01_live", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    bounds = module.load_certified_bounds()
    if bounds["sha256"] != BOUNDS_SHA:
        raise ValueError("Live AMD-01 certified bounds digest changed")
    return module, bounds, sha256(path.read_bytes()).hexdigest()


def factors(scale):
    m2 = scale ** 2
    low = m2 * MP ** 2
    high = m2 ** 3 * MP ** 2
    return {"g_2": low, "f_2": low, "g_3": m2 ** 2, "beta": m2,
            "c_4psi": low, "c_hpsi": high, "c_R2F2": high, "c_hh": low, "c_R2": 1}


def q(value):
    return Fraction(str(value))


def decimal_text(value):
    with localcontext() as context:
        context.prec = 28
        return str(Decimal(value.numerator) / Decimal(value.denominator))


def payloads(scale, coefficient, *, omit=None):
    scale = q(scale)
    common = {"M_s": str(scale), "M_KK": str(scale), "M_P_GeV": str(MP),
              "m_IR_over_M": "1/1000000"}
    return [
        common | {"units": unit} | {
            k: decimal_text(v * factors(scale)[k] if unit == "dimensionless_M" else v)
            for k, v in coefficient.items() if k != omit
        }
        for unit in ("dimensionless_M", "physical_GeV")
    ]


def spectrum(row):
    fa, mv = row["fa"], row["mv"]
    phi1, phi2 = rge.N1_BENCH["M_Phi"]
    return [
        ("S", rge.S_BENCH["M_S"], "real_scalar", 1, (0,)),
        ("D", mv, "dirac", 6, (Fraction(-1, 3),)),
        ("Q", mv, "dirac", 6, (Fraction(2, 3), Fraction(-1, 3))),
        ("PQ", math.sqrt(0.2) * fa, "real_scalar", 1, (0,)),
        ("Phi1", phi1, "complex_scalar", 1, (1, 0)),
        ("Phi2", phi2, "complex_scalar", 1, (1, 0)),
    ]


def current_alpha(mass, flow):
    x, _ = flow.state_at(math.log(mass))
    hyper = 3 * x[0] ** 2 / 5
    weak = x[1] ** 2
    return float(hyper * weak / (hyper + weak) / rge.FOURPI)


def threshold(scale, fields, alpha_at):
    shifts = dict.fromkeys(MATCH_KEYS, Fraction(0))
    integrated = []
    for name, mass, spin, multiplicity, charges in fields:
        if mass <= scale:
            continue
        integrated.append({"field": name, "mass": mass})
        if not any(charges):
            continue
        alpha = q(alpha_at(mass))
        m = q(mass)
        q2 = multiplicity * sum(charge ** 2 for charge in charges)
        q4 = multiplicity * sum(charge ** 4 for charge in charges)
        for key in ("g_2", "f_2"):
            shifts[key] += EH[spin][MATCH_KEYS[key]] * q4 * alpha ** 2 / m ** 4
        shifts["beta"] += EH[spin]["beta"] * q2 * alpha / (q(math.pi) * m ** 2)
    return shifts, integrated


def coefficient_checks():
    spins = ["complex_scalar", "dirac"]
    references = {"g_2": ["2/45", "11/45"], "f_2": ["1/30", "-1/15"],
                  "beta": ["-1/720", "1/360"]}
    return [{"sector": key, "operators_expected": spins, "operators_implemented": list(EH)[:2][::-1],
             "reference_coefficients": [float(Fraction(v)) for v in references[key]],
             "measured_coefficients": [float(EH[spin][short]) for spin in spins]}
            for key, short in MATCH_KEYS.items()]


def baseline(mechanism, scale):
    factors_at_anchor = factors(q(scale))
    return {k: q(BOUNDARY[mechanism].get(k, 0)) / factor for k, factor in factors_at_anchor.items()}


def check_one(gate, bounds, row, rung, scale, mechanism, fields, flow):
    shifts, integrated = threshold(scale, fields, lambda mass: current_alpha(mass, flow))
    # UV scenarios keep the reference dimensionless boundary at each anchor.
    # The sequential EFT transports the physical coefficients from M_U.
    anchor = scale if rung in ("M_U", "Lambda_SMG") else row["mu"]
    coefficient = baseline(mechanism, anchor)
    for k, v in shifts.items():
        coefficient[k] += v
    first, second = [gate.evaluate_uv_vacuum(p, bounds=bounds) for p in payloads(scale, coefficient)]
    differences = [
        abs(value - second[group][name]) / max(1, abs(value))
        for group in ("single_channel_margins", "coupled_multichannel_margins")
        for name, value in first[group].items() if name in second[group]
    ]
    return {"fa": row["fa"], "rung": rung, "scale": scale, "mechanism": mechanism,
            "integrated_masses": [item["mass"] for item in integrated], "integrated_fields": integrated,
            "chh": float(coefficient["c_hh"]), "cR2": float(coefficient["c_R2"]),
            "dimensionless_status": first["status"], "physical_status": second["status"],
            "dimensionless_margin": first.get("min_coupled_margin"),
            "physical_margin": second.get("min_coupled_margin"),
            "max_margin_relative_difference": max(differences, default=None),
            "shift": {k: float(v) for k, v in shifts.items()},
            "dimensionless": first.get("dimensionless_couplings"), "physical": {k: float(v) for k, v in coefficient.items()}}


def controls(gate, bounds):
    good = baseline("mech_b", SMG)
    tests = [
        ("g3", SMG, good | {"g_3": Fraction(10**7) / factors(q(SMG))["g_3"]}, None),
        ("coupled", SMG, good | {"c_hpsi": Fraction(25_000_000) / factors(q(SMG))["c_hpsi"]}, None),
        ("locked_pole", SMG, good, None),
        ("missing", SMG, good, "g_2"),
    ]
    result = []
    for name, scale, coefs, omit in tests:
        for p in payloads(scale, coefs, omit=omit):
            if name == "locked_pole":
                p["m_IR_over_M"] = "0"
            response = gate.evaluate_uv_vacuum(p, bounds=bounds)
            raw = response["status"]
            active = ("coupled" if response.get("excluded_only_by_coupled_sdp") else
                      "single_channel" if raw == "REJECT_SINGLE_CHANNEL" else None)
            status = {"REJECT_SINGLE_CHANNEL": "EXCLUDED", "REJECT_COUPLED_SDP": "EXCLUDED",
                      "FAIL_CLOSED_INVALID": "UNRESOLVED"}.get(raw, raw)
            result.append({"name": name, "convention": p["units"], "status": status,
                           "native_status": raw, "active_family": active,
                           "validation_errors": response.get("validation_errors"),
                           "failed_bounds": response.get("failed_bounds")})
    return result


def score(central_flows):
    gate, bounds, source_sha = live_gate()
    scores = []
    for row, (_, upper) in central_flows:
        fields = spectrum(row)
        phi1, phi2 = rge.N1_BENCH["M_Phi"]
        rungs = {"M_U": row["mu"], "Lambda_SMG": SMG, "S": rge.S_BENCH["M_S"],
                 "VL": row["mv"], "PQ": math.sqrt(0.2) * row["fa"], "Phi1": phi1, "Phi2": phi2}
        for name, scale in rungs.items():
            for mechanism in BOUNDARY:
                scores.append(check_one(gate, bounds, row, name, scale, mechanism, fields, upper))
    return scores, controls(gate, bounds), {"bounds_sha256": bounds["sha256"], "source_sha256": source_sha}
