"""Horizon-indexed roots of the finite, regulated singlet model."""
import json

import mpmath as mp
import numpy as np
from scipy.optimize import brentq

from model import B, MP_GEV, M_SMG, unitarity, waves
from p2_species_audit import c_exact, tau_J
from verdict import DESIGN

PRIMARY = (1e-8, 1e-4, 0.5, 1.15, 1.5, 2.5, 3.5, 5.5, 10.5, 15.5, 20.5)
C_GRAV = 53/30
NAMES = ("graviton", "vector", "Weyl", "Higgs")
BENCHMARK = ("matter_only_switch", "matter_only_all_alpha", "four_state_all_alpha")


def normalized_vector(f48):
    return np.array([0., 0. if f48 else np.sqrt(144/120),
                     -np.sqrt(144/120), 0. if f48 else np.sqrt(4/120)])


def matrix(alpha, x, tau, cols, spin, f48, mode):
    v = normalized_vector(f48)
    w = v @ v
    # The inherited matter annihilation model supplies the rank-one cut.
    # This is a model optical insertion, not a direct regulated loop computation.
    optical = (w+C_GRAV)*(x*tau.real)**2 if mode != BENCHMARK[0] or alpha < 1 else 0
    result = (x*tau + 1j*optical)*np.outer(v,v)
    labels = ["hh_pp" if spin == 4 else "hh_pm", "gg_pm", "psipsi_pm", "scalar"]
    if mode != BENCHMARK[2]:
        labels[3] = "hh_pp"
    for i, ch in enumerate(labels):
        a,b = cols[ch][spin]
        result[i,i] += x*a+x*x*b
    if spin >= 8 and mode == BENCHMARK[2]:
        for i,ch,scale in ((1,"hh_to_gg_pm",np.sqrt(12)),(2,"hh_to_psi_pm",np.sqrt(48))):
            a,b = cols[ch][spin]
            result[0,i] = result[i,0] = scale*(x*a+x*x*b)
    active = [0,2] if f48 else [0,1,2,3]
    if mode != BENCHMARK[2]:
        active = active[1:]
    return result[np.ix_(active,active)]


def initial_crossing(alpha, tau, cols, spin, nf, mode):
    def f(m):
        x = m*m
        T = matrix(alpha,x,tau,cols,spin,nf,mode)
        return float(np.linalg.eigvalsh(unitarity(T)/(x*x))[0])

    ms = np.geomspace(1e-4, 1., 64)
    previous = ms[0]
    old = f(previous)
    if old <= 0:
        return {"root": 0., "case": "already_negative_on_lower_bracket", "start_eigenvalue_scaled": old}
    for m in ms[1:]:
        v = f(m)
        if v < 0:
            root = brentq(f, previous, m, xtol=2e-15)
            return {"root": float(root*MP_GEV), "case": "bracketed",
                    "lower_sign": int(f(root*(1-1e-6)) > 0),
                    "upper_sign": int(f(root*(1+1e-6)) < 0)}
        previous = m
    return {"root": None, "case": "no_sampled_crossing_up_to_planck_mass"}


def solve():
    horizons = DESIGN["domain"]["alpha_max"]
    alpha = sorted(set(PRIMARY) | set(horizons) | {n+0.5 for n in range(101)})
    with mp.workdps(45):
        coefficients = c_exact((2,4,6),250)
        tau = {(a,j,n): tau_J(j,a,coefficients[j],n) for a in alpha for j in (2,4,6) for n in (125,250)}
    curves = {}
    for nf in (False,True):
        for mode in BENCHMARK:
            key = ("Nf48" if nf else "SM48")+"_"+mode
            curves[key] = {}
            for n in (125,250):
                curves[key][n] = {h: [] for h in horizons}
    for a in alpha:
        data = waves(a,B,1,12,include_scalar=True)
        for nf in (False,True):
            for mode in BENCHMARK:
                key = ("Nf48" if nf else "SM48")+"_"+mode
                for n in (125,250):
                    e = initial_crossing(a,tau[a,2,n],data,4,nf,mode)
                    for h in horizons:
                        # Historic comparison uses the published set plus the horizon endpoint.
                        if a <= h and (mode == BENCHMARK[2] or a in PRIMARY or a == h):
                            curves[key][n][h].append({"alpha":a,**e})
    out = {}
    for key,r in curves.items():
        table = {}
        for h in horizons:
            bests = [min(r[n][h],key=lambda row: float("inf") if row["root"] is None else row["root"])
                     for n in (125,250)]
            table[str(h)] = {"levels_125":bests[0],"levels_250":bests[1],"sample_count":len(r[250][h])}
        out[key] = table
    # Explicit four-state higher-spin diagnostic at the two reference masses.
    hsp = []
    for a in (1.5,5.5,10.5,20.5):
        data = waves(a,B,1,12,include_scalar=True)
        for j in (4,6):
            for m in (M_SMG,10**17):
                t = matrix(a,(m/MP_GEV)**2,tau[a,j,250],data,2*j,False,BENCHMARK[2])
                hsp.append({"J":j,"alpha":a,"M_GeV":m,"dimension":len(t),
                            "min_eigenvalue":float(np.linalg.eigvalsh(unitarity(t))[0])})
    return {"horizons":out, "exact_levels_used":250, "horizon_scan_alpha_values":alpha,
            "J2_basis":list(NAMES), "J2_graviton_off_diagonal":0,
            "higher_spin_diagnostic":hsp}


if __name__ == "__main__":
    print(json.dumps(solve(), indent=2, sort_keys=True, allow_nan=False))
