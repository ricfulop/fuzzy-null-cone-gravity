"""Transparent one-operator dim-6 sensitivity examples, not compact predictions."""
import json
from math import pi
from pathlib import Path

HBAR_GEV_S = 6.582119569e-25
SECONDS_PER_YEAR = 31557600
PROTON = 0.938272
MODES = {"e_pi0": (0.134977, 0.13), "nu_Kplus": (0.493677, 0.10)}


def partial_lifetime(mass_x, alpha_x, short_rg, mass_meson, matrix_element):
    wilson = 4*pi*alpha_x*short_rg/mass_x**2
    width = PROTON/(32*pi)*(1-(mass_meson/PROTON)**2)**2*(wilson*matrix_element)**2
    return HBAR_GEV_S/(SECONDS_PER_YEAR*width)


def evaluate():
    return {str(mass): {channel: partial_lifetime(mass, 1/25, 2.5, *data)
                        for channel,data in MODES.items()}
            for mass in (1e15,3e15,1e16,1e17)}


if __name__ == "__main__":
    Path(__file__).with_name("proton_results.json").write_text(json.dumps(evaluate(),indent=2,allow_nan=False)+"\n")
