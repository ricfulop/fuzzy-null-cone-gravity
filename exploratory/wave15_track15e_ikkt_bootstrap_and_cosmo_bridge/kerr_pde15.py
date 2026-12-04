"""Propagate distinct wall-response choices through the pinned Gate 6 Kerr exterior."""

import argparse
from pathlib import Path

import numpy as np
from scipy.signal.windows import tukey

from common import GATE56,HERE,dump,load_sources,repo


def replay(kerr):
    spin = .69
    therm = kerr.kerr_thermo(spin)
    kappa = therm["kappa_H_M"]
    horizon = therm["two_Omega_H_M"]
    carrier = 1.5251-1.1568*(1-spin)**.1292
    dt = .2
    t = np.arange(901)*dt
    incident = np.exp(-.5*((t-28)/5)**2-1j*carrier*(t-28))
    detuning = 2*np.pi*np.fft.fftfreq(len(t),dt)-horizon
    choices = [(0.,1.,0.),(.35,1.,0.),(.8,.35,4.),(.35,1.,5.)]
    mask = (t>=72)&(t<=150)
    cases = []
    for spacing,nth in [(.28,8),(.20,10)]:
        solver = kerr.KerrTeukolsky2Plus1D(spin,s=-2,m=2,rs_min=-28,rs_max=126,
                                            drs_target=spacing,nth=nth)
        arms = []
        for gain,scale,delay in choices:
            rate = scale*kappa
            transfer = -gain*rate/(rate-1j*detuning)*np.exp(1j*detuning*delay)
            drive = np.fft.fft(np.fft.ifft(incident)*transfer)
            out = solver.evolve_horizon_echo_injection(t,drive,obs_rs=42.)
            if not out["finite"]:
                raise ArithmeticError("Nonfinite Kerr propagation")
            h = kerr.psi4_to_strain_fd(t,out["wf_l2"],f_low_M=.14)[mask]
            segment = h*tukey(len(h),alpha=.30)
            arms.append({"gain":gain,"width_over_kappa":scale,"delay_M":delay,
                         "strain_segment_norm":float(np.linalg.norm(segment)),
                         "peak_time_M":float(t[mask][int(np.argmax(abs(segment)))]) if gain else None,
                         "curvature_l3_norm":float(np.linalg.norm(out["wf_l3"][mask]))})
        cases.append({"dr_star_M":float(solver.drs),"angular_nodes":nth,"arms":arms})
    return {"spin":spin,"carrier_M":carrier,"T_H_M":therm["T_H_M"],"same_diamond_b_D":45,
            "scope":"Linear, one-pass characteristic injection at the computational wall. "
                     "Response choices are inputs, with no Kerr feedback and no parameter estimation.",
            "cases":cases}


def run(root,out):
    with load_sources(root,{GATE56:["kerr_track4.py"]},["kerr_track4"]) as (kerr,):
        result = replay(kerr)
    dump(out/"kerr_exterior_replay.json",result)
    return result


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path)
    parser.add_argument("--out",type=Path,default=HERE)
    args = parser.parse_args()
    run(args.root or repo(),args.out)
