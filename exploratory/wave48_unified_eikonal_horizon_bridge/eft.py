"""Score the strict Wave 47 B coefficients against the live AMD-01 gate."""
from decimal import Decimal, localcontext
from hashlib import sha256
import importlib.util
import json
from math import comb
from pathlib import Path

from scipy.special import zeta

from eikonal import M_REF, SPECIES, W
from verdict import DESIGN

HERE = Path(__file__).resolve().parent
GATE = HERE.parent/"wave43_w26_1r2_uv_gate_patch"/"uv_eft_gate.py"
KEYS = ("g_2", "f_2", "g_3", "beta", "c_R2", "c_hpsi", "c_R2F2", "c_hh", "c_4psi")
MASS_EXPONENTS = ((2,2), (2,2), (4,0), (2,0), (0,0), (6,2), (6,2), (2,2), (2,2))


def run():
    accepted = json.loads((HERE/"inputs"/"amd01_acceptance.json").read_text())
    bounds = GATE.parent/"results"/"gate_bounds.json"
    digest = sha256(bounds.read_bytes()).hexdigest()
    if (digest != accepted["bounds_sha256"] or digest != DESIGN["u1"]["bounds_sha256"]
            or accepted["amendment_id"] != "AMD-01" or accepted["status"] != "ACCEPTED"):
        raise ValueError("AMD-01 acceptance or bounds hash mismatch")
    spec = importlib.util.spec_from_file_location("wave48_live_uv_gate", GATE)
    uv = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(uv)
    if sha256(GATE.read_bytes()).hexdigest() != "613321b880cae4eba0a65f3058fd58dba89dc798af68132b30ba807be01dd646":
        raise ValueError("Live gate source differs from pinned W47 source")
    cert = uv.load_certified_bounds()
    with localcontext() as ctx:
        ctx.prec = 65
        moment3 = 30*(13*Decimal(2).ln()-9)
        zeta3 = (Decimal(5)/2)*sum(Decimal((-1)**(k-1))/Decimal(k**3*comb(2*k,k))
                                  for k in range(1, 120))
        gamma_s4 = str(2*zeta3*moment3)
    # B has no flat-space curvature-squared term. The smeared HH remainder
    # begins with its quartic numerator; its quadratic coefficient vanishes.
    values = list(map(Decimal, ("2", "0", "0", "0", "0", gamma_s4, "0", "0", "1")))
    outputs = []
    for scale in (M_REF, SPECIES):
        units, mass = {}, round(scale*W.MP_GEV)
        for unit in DESIGN["u1"]["eft_units"]:
            with localcontext() as ctx:
                ctx.prec = 42
                coefficients = {
                    k: format(value if unit=="dimensionless_M" else value/(Decimal(mass)**m * Decimal(W.MP_GEV)**g), ".35E")
                    for k, value, (m,g) in zip(KEYS, values, MASS_EXPONENTS)}
            params = dict(**coefficients, units=unit, M_s=str(mass), M_KK=str(mass),
                          M_P_GeV=str(W.MP_GEV), m_IR_over_M="1/1000000")
            score = uv.evaluate_uv_vacuum(params, bounds=cert)
            converted = score["dimensionless_couplings"]
            units[unit] = dict(status=score["status"], c_hh=converted["c_hh_M2_MP2"],
                               c_R2=converted["c_R2"], min_margin=min(
                                   score["min_single_channel_margin"], score["min_coupled_margin"]),
                               parameters=params)
        outputs.append(dict(mass_gev=mass, units=units))
    return dict(sha256=digest, rungs=outputs, gamma_hh_quartic=gamma_s4,
                scipy_zeta3=float(zeta(3, 1)))
