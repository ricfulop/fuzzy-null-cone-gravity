"""Shared constants and strict-JSON helpers for the X23E audit (independent of 23E code)."""
import json
from math import pi, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"

# zeta(3) to 22 digits (Apery's constant); double precision is used downstream.
ZETA3 = 1.2020569031595942853997
A_E3 = 2 * pi                    # O(1) E3 on a rigid dP5: a = 2 pi
D_SWISS = 1 / (3 * sqrt(2))      # V = d (tau_b^{3/2} - tau_3^{3/2} - tau_4^{3/2}), d = 1/(3 sqrt 2)
CHI_X = -96                      # Euler number of the Model I threefold
CHI_HAT = -56                    # O7-corrected chi-hat = -96 + 2 * D5^3 (D5^3 = 20)
CHI_DP5 = 8                      # Euler number of a dP5 (3 + 5)
K2_DP5 = 4                       # K_S^2 = 9 - 5

AUDITED_COMMIT = "69abfc49f7ba804c6ef7c3dbcf6ee5e40d7adde4"
DESIGN_COMMIT = "96276c15c98f8c10edf651588af1f5830b10572e"
BASE_COMMIT = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"


def xi_of(euler_abs):
    """BBHL xi = |chi| zeta(3) / (2 (2 pi)^3), string-frame, l_s = 2 pi sqrt(alpha')."""
    return euler_abs * ZETA3 / (2 * (2 * pi) ** 3)


def dump(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(data, allow_nan=False, indent=1, sort_keys=True) + "\n"
    path.write_text(text, encoding="utf-8")
    return text


def load(path):
    with open(path, encoding="utf-8") as handle:
        return json.load(handle)
