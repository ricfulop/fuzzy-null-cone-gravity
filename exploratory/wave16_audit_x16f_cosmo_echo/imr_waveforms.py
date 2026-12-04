"""Generate independent IMRPhenomXPHM merger-ringdown templates for the ringdown-subtraction test.

Run in a lalsuite environment (see README). Parameters are GWOSC catalogue medians
(GWTC-1 for GW150914, GWTC-2.1 for GW190519_153544), redshifted to the detector frame, with
aligned spins set to chi_eff. Amplitude, phase and arrival time are fitted per detector
afterwards (echo_audit.py ringdown stage), so the inclination and distance only set a reference.
"""
import json
from pathlib import Path

import lal
import lalsimulation as ls
import numpy as np

HERE = Path(__file__).resolve().parent
FS = 4096
EVENTS = {
    "GW150914": {"m1_src": 35.6, "m2_src": 30.6, "z": 0.09, "chi": -0.01, "dl_mpc": 440.0, "iota": 2.7, "fmin": 20.0},
    "GW190519_153544": {"m1_src": 65.1, "m2_src": 40.8, "z": 0.45, "chi": 0.33, "dl_mpc": 2600.0, "iota": 0.8, "fmin": 15.0},
}
SCALES = (0.95, 1.0, 1.05)


def generate(p, scale):
    m1 = p["m1_src"] * (1 + p["z"]) * scale * lal.MSUN_SI
    m2 = p["m2_src"] * (1 + p["z"]) * scale * lal.MSUN_SI
    params = lal.CreateDict()
    hp, hc = ls.SimInspiralChooseTDWaveform(
        m1, m2, 0.0, 0.0, p["chi"], 0.0, 0.0, p["chi"], p["dl_mpc"] * 1e6 * lal.PC_SI, p["iota"],
        0.0, 0.0, 0.0, 0.0, 1.0 / FS, p["fmin"], 20.0, params, ls.GetApproximantFromString("IMRPhenomXPHM"))
    a, b = np.array(hp.data.data), np.array(hc.data.data)
    peak = int(np.argmax(a * a + b * b))
    return a, b, peak


def main():
    out = {}
    for name, p in EVENTS.items():
        entry = {"approximant": "IMRPhenomXPHM", "lalsimulation_version": ls.__version__,
                 "parameters": p, "mass_scales": list(SCALES), "hplus": {}, "hcross": {}, "peak_index": {}}
        for s in SCALES:
            a, b, peak = generate(p, s)
            entry["hplus"][str(s)] = [float(v) for v in a]
            entry["hcross"][str(s)] = [float(v) for v in b]
            entry["peak_index"][str(s)] = peak
        out[name] = entry
        print(name, {s: len(out[name]["hplus"][str(s)]) for s in SCALES})
    (HERE / "imr_waveforms.json").write_text(json.dumps(out, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
