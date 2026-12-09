"""Dimensionally strict coupling extraction and live EFT scoring."""
from decimal import Decimal, localcontext
from fractions import Fraction
from hashlib import sha256
import importlib.util
from itertools import product
from pathlib import Path
import json

import mpmath as mp

from model import AUDIT, B, C, MP_GEV, M_SMG
from verdict import DESIGN
from p3_taylor_gate_audit import Model, extract, moments_adaptive, wall

ROOT = AUDIT.parents[1]
PATCH = ROOT / "exploratory/wave43_w26_1r2_uv_gate_patch"
ACCEPTANCE = ROOT / "artifacts/wave43-w26-1r2-amd01-acceptance-2026-12-08.json"
KEYS = ("g_2", "f_2", "g_3", "beta", "c_R2", "c_hpsi", "c_R2F2", "c_hh", "c_4psi")
OLD_NAMES = {B: "mech_b_sm48_pole_free", C: "mech_c_sm48_hybrid"}
EXPONENTS = ((2,2), (2,2), (4,0), (2,0), (0,0), (6,2), (6,2), (2,2), (2,2))


def load_gate():
    raw = json.loads(ACCEPTANCE.read_text())
    bounds_hash = sha256((PATCH / "results/gate_bounds.json").read_bytes()).hexdigest()
    assert bounds_hash == DESIGN["bounds_sha256"] == raw["bounds_sha256"]
    module = PATCH / "uv_eft_gate.py"
    module_hash = sha256(module.read_bytes()).hexdigest()
    assert module_hash == "613321b880cae4eba0a65f3058fd58dba89dc798af68132b30ba807be01dd646"
    assert raw["amendment_id"] == "AMD-01" and raw["status"] == "ACCEPTED"
    assert raw["accepted_verdict"] == "PATCH_VERIFIED" and raw["lane_commit"].startswith("ef784e0c")
    spec = importlib.util.spec_from_file_location("live_uv_gate", module)
    uv = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(uv)
    assert uv.BOUNDS_SHA256 == bounds_hash
    return uv


def taylor(mechanism):
    with mp.workdps(70):
        hybrid = mechanism == C
        model = Model(OLD_NAMES[mechanism], 64)
        values, imaginary = extract(model, "0.05")
        alternate, _ = extract(model, "0.02")
        moments = moments_adaptive(model.kind, (2, 3, 5, 6))
        w2, w3, w5, w6 = (moments[k] for k in (2, 3, 5, 6))
        # Use target binary64 settings for the precision comparison.
        closed = {"g_2": mp.mpf(2), "f_2": 2*mp.mpf(0.2) if hybrid else 0,
                  "g_3": mp.mpf(0.05) if hybrid else 0,
                  "beta": mp.mpf(0.4)*mp.sqrt(w2) if hybrid else 0,
                  "c_R2": 0, "c_R2F2": mp.mpf(0.015) if hybrid else 0,
                  "c_hpsi": 2*mp.zeta(3)*w3, "c_hh_strict": 0, "c_4psi": mp.mpf(1),
                  "g0_R4": 2*mp.zeta(3)*w3, "g2_D4R4": 2*mp.zeta(5)*w5,
                  "g3_D6R4": 2*mp.zeta(3)**2*w6}
        key_errors = {k: float(max(abs(values[k]-v), abs(alternate[k]-values[k]),abs(imaginary.get(k, 0)))
                               / max(1, abs(v))) for k,v in closed.items()}
        from w46_amp import gl, weight, SUPPORT
        q, gw = gl(48)
        lo, hi = SUPPORT[model.kind]
        nodes = lo+(hi-lo)*(1+q)/2
        numeric = {str(k): float(abs(mp.mpf(float(gw @ (weight(nodes, model.kind)*nodes**(-k))*(hi-lo)/2))-moments[k])
                                 /abs(moments[k])) for k in (2,3,5,6)}
        a2d = [closed[k] for k in ("g0_R4","g2_D4R4","g3_D6R4")]
        return {
            "values": {k: mp.nstr(v, 61) for k,v in closed.items()},
            "max_scaled_error": max(key_errors.values()), "errors": key_errors,
            "float64_moment_relative_disagreement": numeric,
            "A2d": {"positive": min(a2d) > 0, "ratios_to_R4": [float(v/a2d[0]) for v in a2d[1:]],
                    "passes": bool(0 < max(a2d[1:]) <= a2d[0] and min(a2d) > 0)},
            "c_R2_basis": "Set by absence of a flat-space R^2 contact."
        }


def decimal_string(q):
    with localcontext() as ctx:
        ctx.prec = 36
        return str(Decimal(q.numerator) / Decimal(q.denominator))


def live(coefficients, masses):
    uv = load_gate()
    parsed = uv.load_certified_bounds()
    values = {k: Fraction(coefficients["c_hh_strict" if k == "c_hh" else k]) for k in KEYS}
    out = {}
    for mass in sorted(set(masses)):
        mass = int(mass)
        p = dict(M_s=str(mass), M_KK=str(mass), M_P_GeV=str(MP_GEV), m_IR_over_M="1/1000000")
        dim = {k: decimal_string(v) for k, v in values.items()}
        phys = {k: decimal_string(values[k]/(mass**m * MP_GEV**g)) for k,(m,g) in zip(KEYS, EXPONENTS)}
        out[str(mass)] = {unit: uv.evaluate_uv_vacuum({**p, **vals, "units": unit}, bounds=parsed)
                          for unit, vals in (("dimensionless_M", dim), ("physical_GeV", phys))}
    raw = json.loads((PATCH / "results/gate_bounds.json").read_text())
    with mp.workdps(70):
        result = wall(raw, values)
        wall_value = int(result.pop("_chpsi_max"))
        result.pop("_c4_min")
    base = {"M_s": str(M_SMG), "M_KK": str(M_SMG), "M_P_GeV": str(MP_GEV), "m_IR_over_M": "1/1000000",
            "units": "dimensionless_M", **dim}
    witness = "W26_1R_witness_rn_wgc_5x5"
    result["witness_key"] = witness
    result["live_sides"] = [
        uv.evaluate_uv_vacuum({**base, "c_hpsi": str(k)}, bounds=parsed)
        for k in (wall_value, wall_value+1)
    ]
    return {"rungs": out, "wall": result, "transfer_significant_digits": 36}


FIELDS = {
    "Q": (3,2,1,1,0), "L": (1,2,-3,0,1), "u^c": (3,1,-4,-1,0),
    "d^c": (3,1,2,-1,0), "e^c": (1,1,6,0,-1), "nu^c": (1,1,0,0,-1),
}


def proton():
    components = [(g, rep, c, i) for g in range(3)
                  for rep, (colors, weak, *_) in FIELDS.items()
                  for c,i in product(range(colors),range(weak))]

    def charge(legs):
        return tuple(sum(sign * FIELDS[leg[1]][column] for leg,sign in legs) for column in (2,3,4))

    q = {name: tuple(sum(FIELDS[rep][column] for rep in reps) for column in (2,3,4))
         for name,reps in {"QQQL": ("Q","Q","Q","L"), "uude": ("u^c","u^c","d^c","e^c")}.items()}
    overlaps = {op: 0 for op in q}
    hist = {}
    for a,b in product(components, repeat=2):
        tensors = (((a,1),(a,-1),(b,-1),(b,1)), ((a,1),(b,1),(a,-1),(b,-1)))
        for legs in tensors:
            delta = charge(legs)
            hist[str(delta)] = hist.get(str(delta),0)+1
            for op,target in q.items():
                overlaps[op] += int(delta == target or delta == tuple(-v for v in target))
    content = [FIELDS[leg[1]] for leg in components]
    anomalies = {
        "sum_6Y": sum(y for _,_,y,_,_ in content),
        "sum_6Y_cubed": sum(y**3 for _,_,y,_,_ in content),
        "SU3_squared_scaled": sum(y for colors,_,y,_,_ in content if colors == 3),
        "SU2_squared_scaled": sum(y for _,weak,y,_,_ in content if weak == 2),
        "SU3_cubed_scaled": sum(1 if leg[1] == "Q" else -1 for leg in components if FIELDS[leg[1]][0] == 3),
        "SU2_doublet_global_parity": sum(weak == 2 for _,weak,_,_,_ in content)//2 % 2,
        "sum_3B_minus_3L": sum(b-3*l for _,_,_,b,l in content),
        "sum_3B_minus_3L_cubed": sum((b-3*l)**3 for _,_,_,b,l in content),
    }
    return {"anomaly_traces":anomalies, "Weyl_components": len(components), "tensor_count": sum(hist.values()), "charge_histogram_6Y_3B_L": hist,
            "operator_charges_6Y_3B_L": q, "projection_nonzero_counts": overlaps}


def scoring_masses():
    path = Path(__file__).resolve().with_name("results") / "species.json"
    primary = json.loads(path.read_text())["horizons"]["SM48_four_state_all_alpha"]
    reference = [int(primary[h]["levels_250"]["root"]) for h in ("20.5", "100.5")]
    return [M_SMG, 10**16, 10**17, *reference, 4*10**17, MP_GEV//2-1, MP_GEV//2, MP_GEV]


def run():
    masses = scoring_masses()
    return {"mechanisms": {k: {"taylor": (t := taylor(k)), "live": live(t["values"], masses)} for k in (B,C)},
            "proton": proton(), "bounds_sha256": DESIGN["bounds_sha256"]}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True, allow_nan=False))
