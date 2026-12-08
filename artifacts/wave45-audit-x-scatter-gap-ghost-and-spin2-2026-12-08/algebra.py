"""Independent inverse moments, smearing, harmonic differences and gate scores."""

import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np
import sympy as sp
from flint import arb, ctx

ROOT = Path(__file__).resolve().parents[2]
M_GEV, PLANCK_GEV = 3290000000000000, 2435360000000000000
RHO = (M_GEV / PLANCK_GEV) ** 2
PATCH = ROOT / "exploratory/wave43_w26_1r2_uv_gate_patch"
ACCEPTANCE = ROOT / "artifacts/wave43-w26-1r2-amd01-acceptance-2026-12-08.json"


def gate_score(entries, mass=M_GEV):
    spec = importlib.util.spec_from_file_location("uv_eft_gate", PATCH / "uv_eft_gate.py")
    gate = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(gate)
    accepted = json.loads(ACCEPTANCE.read_text())
    bounds_hash = hashlib.sha256((PATCH / "results/gate_bounds.json").read_bytes()).hexdigest()
    assert accepted["status"] == "ACCEPTED" and accepted["accepted_verdict"] == "PATCH_VERIFIED"
    assert accepted["amendment_id"] == "AMD-01"
    assert bounds_hash == gate.BOUNDS_SHA256 == accepted["bounds_sha256"]
    params = dict.fromkeys(("g_2", "f_2", "g_3", "beta", "c_R2", "c_hpsi", "c_hh", "c_R2F2", "c_4psi"), "0")
    params.update({key: str(value) for key, value in entries.items()})
    params.update(M_s=str(mass), M_KK=str(2 * mass), units="dimensionless_M",
                  m_IR_over_M="1/1000000", include_ir_const_c0=True)
    result = gate.evaluate_uv_vacuum(params)
    return {key: result[key] for key in ("status", "min_single_channel_margin",
                                         "min_coupled_margin", "failed_bounds")}


def smearing():
    p, y, eps = sp.symbols("p y eps")
    phi = (1-p)**6 * (23*p + 30*p**2 + 395*p**3)
    # Divide each moment equation by eps^(2m+1) before solving it symbolically.
    matrix = sp.Matrix(3, 3, lambda m, k: sp.integrate(y**k*(1-y)**2*(1+y)**(2*m), (y, 0, 1)))
    rhs = sp.Matrix([sp.integrate(sp.expand(phi.subs(p, eps*y)*y**(2*m)), (y, 0, 1))
                     for m in range(3)])
    eta = matrix.inv() * rhs
    assert all(sp.expand(defect) == 0 for defect in matrix*eta - rhs)
    return [sp.integrate(p**(2*m)*phi, (p, 0, 1)) for m in range(4)]


def inverse_moments(area, cutoff_sq):
    p = area//4 + 2
    levels = (p-1)//2
    angle = arb.pi()/p
    norm = (levels*angle).sin()**2
    previous = arb(0)
    moments = [arb(0) for _ in range(4)]
    ck = arb(73)/(480*arb.pi()**2)
    for k in range(1, levels+1):
        t = cutoff_sq * (k*angle).sin()**2/norm
        weight = ck*(t-previous)
        term = weight
        for index in range(4):
            term /= t
            moments[index] += term
        previous = t
    # Formal power series division: (1 - s Pi) (G - 1/s) = Pi.
    laurent = []
    for index, coefficient in enumerate(moments):
        laurent.append(coefficient + sum(moments[k]*laurent[index-k-1] for k in range(index)))
    return laurent


def optical():
    z = sp.Symbol("z")
    spins = range(0, 41, 2)
    d = [4*sp.integrate(sp.cancel((1-sp.legendre(j, z))/(1-z*z)), (z, 0, 1))
         for j in spins]
    assert d == [4*sp.harmonic(j) for j in spins]
    first = d[:11]
    mean = sum(first)/11
    floors = [sum((value-mean)**2 for value in first), first[-1]**2/4]
    return {"d_J": dict(zip(spins, map(str, d))), "floors_exact": list(map(str, floors)),
            "floors": list(map(float, floors)), "two_spin": [str(d[2]**2/2), str(d[2]**2/4)]}


def rebuild():
    ctx.prec = 192
    mu = [arb(str(value)) for value in smearing()]
    maps = {}
    for name in ("task_map", "fixed_MP", "fixed_Lambda_SMG"):
        rows = []
        for area in (128*2**i for i in range(10)):
            lam2 = {"task_map": arb(4)/area, "fixed_MP": arb(1),
                    "fixed_Lambda_SMG": (arb(M_GEV)/PLANCK_GEV)**2}[name]
            m1, m2, m3, m4 = inverse_moments(area, lam2)
            shift = -mu[0]*lam2*m1 + 6*mu[1]*lam2**2*m2 - 6*mu[2]*lam2**3*m3
            rows.append([area, *map(float, (m1, m2, m3, m4, shift))])
        slopes = np.polyfit(np.log2([row[0] for row in rows[-4:]]),
                            np.log2(np.array([row[1:5] for row in rows[-4:]])), 1)[0]
        maps[name] = {"rows_A_M1_M2_M3_M4_shift": rows, "slopes": slopes.tolist()}
    ghost = maps["fixed_Lambda_SMG"]["rows_A_M1_M2_M3_M4_shift"][-1][-1]
    return {"maps": maps, "smearing_moments": list(map(str, smearing())),
            "ghost_gate": gate_score({"g_2": ghost, "c_hh": ghost}), "optical": optical()}
