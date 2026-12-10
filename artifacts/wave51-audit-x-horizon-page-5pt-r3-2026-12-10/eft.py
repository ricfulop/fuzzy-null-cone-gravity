"""Friedrichs inverse moments, live Wilson scoring, and eikonal threshold sensitivity."""
from decimal import Decimal, localcontext
from functools import cache
from hashlib import sha256
import importlib.util
import json
import math
from pathlib import Path
import sys

import mpmath
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
DESIGN = json.loads((HERE/"design_gate.json").read_text())["h3"]
BOUNDS = "eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1"
GATE = "613321b880cae4eba0a65f3058fd58dba89dc798af68132b30ba807be01dd646"
WP = 2435360000000000000


def moments(dps):
    ctx = mpmath.mp.clone()
    ctx.dps = dps
    # Change variables x=tanh(y) to flatten the essential zeros of the bump
    # at both compact-support endpoints.
    def mean(power):
        return ctx.quad(lambda y: ctx.exp(-ctx.cosh(y)**2)/ctx.cosh(y)**2 /
                        ((7+3*ctx.tanh(y))/4)**power,[-6,-4,-2,0,2,4,6])

    norm = mean(0)
    z3,z5 = ctx.zeta(3),ctx.zeta(5)
    return [ctx.nstr(value,dps-4) for value in (2*z3*mean(3)/norm,2*z5*mean(5)/norm,2*z3*z3*mean(6)/norm)]


def gate_scores(root, values, source_rows):
    lane = root/"exploratory/wave43_w26_1r2_uv_gate_patch"
    gate = lane/"uv_eft_gate.py"
    bounds = lane/"results/gate_bounds.json"
    acceptance = root/"exploratory/wave48_unified_eikonal_horizon_bridge/inputs/amd01_acceptance.json"
    expected = ("AMD-01","ACCEPTED",BOUNDS)
    accepted = json.loads(acceptance.read_bytes())
    if (accepted["amendment_id"],accepted["status"],accepted["bounds_sha256"]) != expected:
        raise ValueError("AMD-01 acceptance mismatch")
    for path, digest in [(gate,GATE),(bounds,BOUNDS)]:
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError("Gate input differs from pinned digest")
    spec = importlib.util.spec_from_file_location("live_amd_gate",gate)
    uv = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(uv)
    certified = uv.load_certified_bounds(lane)

    def score(mass, unit, multiplier):
        co = values.copy()
        with localcontext() as ctx:
            ctx.prec = 70
            co["c_R2F2"] *= Decimal(multiplier)
            if unit=="physical_GeV":
                denominator = Decimal(mass)**6 * Decimal(WP)**2
                for key in ("c_hpsi","c_R2F2"):
                    co[key] /= denominator
        params = {k:format(v,".51E") if v else "0" for k,v in co.items()}
        params.update(units=unit,M_s=str(mass),M_KK=str(mass),M_P_GeV=str(WP),m_IR_over_M="1/1000000")
        result = uv.evaluate_uv_vacuum(params,bounds=certified)
        fields = ("status","validation_errors","single_channel_margins","coupled_multichannel_margins",
                  "failed_bounds","undecided_bounds","min_single_channel_margin","min_coupled_margin",
                  "dimensionless_couplings")
        entry = {key:result[key] for key in fields if key in result}
        entry["parameters"] = params
        if "min_single_channel_margin" in entry:
            entry["min_margin"] = min(entry["min_single_channel_margin"],entry["min_coupled_margin"])
        return entry

    sweep = []
    for multiplier in ("-2","0","0.5","1","2","10","100","1000"):
        rungs = []
        for entry in source_rows:
            mass = entry["mass_gev"]
            scores = {unit:score(mass,unit,multiplier) for unit in ("dimensionless_M","physical_GeV")}
            rungs.append({"label":entry["label"],"mass_gev":mass,"units":scores})
        sweep.append({"multiplier":multiplier,"rungs":rungs})
    return {"gate_sha256":GATE,"bounds_sha256":BOUNDS,"acceptance":expected[0],"sweep":sweep}


def sensitivity(root, data, reference):
    sys.path.insert(0,str(root/"exploratory/wave49_cinf_eikonal_3pm_bridge"))
    from e2_eikonal_3pm import phases, CHANNELS
    canonical = data["scale"]["canonical"]
    horizons = reference["horizons"]
    e_h = horizons[-1]["root_gev"] * math.sqrt(DESIGN["alpha"])/WP
    result = []
    alphas = [8., 16., 32., 64., 100.5, 150.5, 200.5, 300.5, 500.5, 700.5,
              1000., 1000.0001, 1000.5, 2000., 3000., 4000., 6000., 10000., 30000., 100000.]

    for label, mass in (("W411",canonical),("W292",canonical*math.sqrt(411/292)),
                        ("prior",data["scale"]["prior"]),("A13_mass",reference["ceiling_gev"])):
        scale = mass/WP

        @cache
        def phase(alpha, order):
            impact = 5/(scale*math.sqrt(alpha))
            diagonal = phases(alpha,scale,impact,order=order,use_regge=alpha>1000)[0,:len(CHANNELS)]
            return float(2*max(abs(diagonal)))

        comparison_alpha = (e_h/scale)**2
        target = phase(comparison_alpha,128)
        for order in (128,256):
            rows = [{"alpha":a,"two_delta":phase(a,order),"energy_over_mp":scale*math.sqrt(a)} for a in alphas]
            for threshold in DESIGN["thresholds"]:
                bracket = next(((lo,hi) for lo,hi in zip(alphas,alphas[1:])
                                if phase(lo,order)<threshold<=phase(hi,order)),None)
                alpha = brentq(lambda a:phase(a,order)-threshold,*bracket) if bracket else None
                energy = scale*math.sqrt(alpha) if alpha is not None else None
                result.append({"calibration":label,"mass_gev":mass,"order":order,
                               "threshold":threshold,"boundary_alpha":alpha,"boundary_energy_over_mp":energy,
                               "classification":"unbracketed" if energy is None else
                               ("eikonal_artifact" if energy<=e_h else "perturbative_species_bound"),
                               "phase_at_horizon_energy":target,"horizon_energy_over_mp":e_h,
                               "rows":rows if threshold==1 else []})
    return result


def run(source):
    base = json.loads((source/"results/spark_payload.json").read_bytes())
    source_h3 = base["h3"]
    coefficients = dict(zip(("g0","g2","g3"),moments(78)))
    comparison = dict(zip(("g0","g2","g3"),moments(58)))
    values = dict.fromkeys(source_h3["wilson"]["values"], Decimal(0))
    for key in ("c_hpsi","c_R2F2"):
        values[key] = Decimal(coefficients["g0"])
    root = source.parents[1]
    gate = gate_scores(root,values,source_h3["gate"]["rungs"])
    model = sensitivity(root,base,source_h3["a13"])
    return {"coefficients":coefficients,"precision_check":comparison,
            "values":{k:str(v) for k,v in values.items()},"gate":gate,
            "a13":model,"ceiling_gev":source_h3["a13"]["ceiling_gev"]}


if __name__=="__main__":
    print(json.dumps(run(Path(sys.argv[1]).resolve()),indent=2,allow_nan=False))
