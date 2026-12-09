"""Score the strict C-infinity UV couplings against the live AMD-01 W26-1R2 gate."""
from decimal import Decimal, localcontext
from hashlib import sha256
import importlib.util
import json
from pathlib import Path

from cinf_kernel import W, decimal_moments_and_couplings
from verdict import DESIGN, M_SMG_GEV, MP_GEV

HERE = Path(__file__).resolve().parent
EXPLORATORY = HERE.parents[1] / "exploratory"
GATE = EXPLORATORY / "wave43_w26_1r2_uv_gate_patch" / "uv_eft_gate.py"
ACCEPTANCE = EXPLORATORY / "wave48_unified_eikonal_horizon_bridge" / "inputs" / "amd01_acceptance.json"
PINNED_GATE_SHA256 = "613321b880cae4eba0a65f3058fd58dba89dc798af68132b30ba807be01dd646"
KEYS = ("g_2", "f_2", "g_3", "beta", "c_R2", "c_hpsi", "c_R2F2", "c_hh", "c_4psi")
MASS_EXPONENTS = ((2, 2), (2, 2), (4, 0), (2, 0), (0, 0), (6, 2), (6, 2), (2, 2), (2, 2))


def load_live_gate():
    accepted = json.loads(ACCEPTANCE.read_text())
    bounds = GATE.parent / "results" / "gate_bounds.json"
    digest = sha256(bounds.read_bytes()).hexdigest()
    if (
        digest != accepted["bounds_sha256"]
        or digest != DESIGN["e1"]["bounds_sha256"]
        or accepted["amendment_id"] != "AMD-01"
        or accepted["status"] != "ACCEPTED"
    ):
        raise ValueError("AMD-01 acceptance or bounds hash mismatch")
    if sha256(GATE.read_bytes()).hexdigest() != PINNED_GATE_SHA256:
        raise ValueError("Live gate source differs from pinned W43/W47 source")
    spec = importlib.util.spec_from_file_location("wave49_live_uv_gate", GATE)
    uv = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(uv)
    return uv, uv.load_certified_bounds(), digest


def score_rung(uv, cert, mass_gev, values, units_list):
    units = {}
    mass_int = int(round(mass_gev))
    for unit in units_list:
        with localcontext() as ctx:
            ctx.prec = 44
            coefficients = {
                k: format(
                    val if unit == "dimensionless_M" else val / (Decimal(mass_int) ** m * Decimal(MP_GEV) ** g),
                    ".35E",
                )
                for k, val, (m, g) in zip(KEYS, values, MASS_EXPONENTS)
            }
        params = dict(
            **coefficients,
            units=unit,
            M_s=str(mass_int),
            M_KK=str(mass_int),
            M_P_GeV=str(MP_GEV),
            m_IR_over_M="1/1000000",
        )
        score = uv.evaluate_uv_vacuum(params, bounds=cert)
        if score["status"] == "ADMISSIBLE":
            conv = score["dimensionless_couplings"]
            units[unit] = {
                "status": score["status"],
                "c_hh": conv["c_hh_M2_MP2"],
                "c_R2": conv["c_R2"],
                "min_margin": min(score["min_single_channel_margin"], score["min_coupled_margin"]),
                "min_single_channel_margin": score["min_single_channel_margin"],
                "min_coupled_margin": score["min_coupled_margin"],
                "parameters": params,
            }
        else:
            units[unit] = {
                "status": score["status"],
                "validation_errors": list(score.get("validation_errors", [])),
                "parameters": params,
            }
    return {"mass_gev": mass_int, "units": units}


def run(species_ceiling_gev=None):
    uv, cert, digest = load_live_gate()
    dec = decimal_moments_and_couplings()
    g0 = dec["g0_R4"]
    # Strict C-infinity UV model has zero flat-space R^2 contact and zero s^2 hh contact.
    values = [
        Decimal("2"),
        Decimal("0"),
        Decimal("0"),
        Decimal("0"),
        Decimal("0"),
        g0,
        Decimal("0"),
        Decimal("0"),
        Decimal("1"),
    ]
    w48_species_gev = round(DESIGN["e2"]["sub_ceiling_masses_over_mp"][1] * MP_GEV)
    cinf_species_gev = round(species_ceiling_gev) if species_ceiling_gev is not None else round(0.01954553 * MP_GEV)
    admissible_masses = [
        ("M_SMG", M_SMG_GEV),
        ("Lambda_sp_W48", w48_species_gev),
        ("Lambda_sp_Cinf", cinf_species_gev),
    ]
    rejected_masses = [
        ("MP_half", MP_GEV // 2),
        ("heavy_0p632_MP", round(DESIGN["e2"]["heavy_masses_over_mp"][-1] * MP_GEV)),
    ]
    admissible_rungs = []
    for label, m_gev in admissible_masses:
        row = score_rung(uv, cert, m_gev, values, DESIGN["e1"]["eft_units"])
        row["label"] = label
        admissible_rungs.append(row)
    rejected_rungs = []
    for label, m_gev in rejected_masses:
        row = score_rung(uv, cert, m_gev, values, ["dimensionless_M"])
        row["label"] = label
        rejected_rungs.append(row)
    return {
        "sha256": digest,
        "gamma_hh_quartic_65d": format(g0, ".60E"),
        "g2_D4R4_65d": format(dec["g2_D4R4"], ".60E"),
        "g3_D6R4_65d": format(dec["g3_D6R4"], ".60E"),
        "trapz_rel_diff_256_512": dec["trapz_rel_diff_256_512"],
        "admissible_rungs": admissible_rungs,
        "rejected_rungs": rejected_rungs,
    }
