"""Canonical C1a-N1 pure Dirac parameter point and exact shared invariants (Wave 51 Track 11, R5)."""
from __future__ import annotations

from decimal import Decimal, getcontext
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
if str(HERE / "reference") not in sys.path:
    sys.path.insert(0, str(HERE / "reference"))

import tensor_rge as tr

P = json.loads((HERE / "parameters.json").read_text())
GATE = json.loads((HERE / "design_gate.json").read_text())

HBAR = 6.582119569e-25
V_EW = 246.22
MP = tr.MP
BASE_W = tr.BASE_W

# Exact UV on-shell degrees of freedom and species weight W = 411 (zero added colored multiplets)
UV_CONTENT = {
    "SM gauge and complex Higgs": (28, 0, 0),
    "SM Weyl matter": (0, 90, 0),
    "three right-handed neutrinos": (0, 6, 0),
    "real singlet": (1, 0, 1),
    "complex PQ": (2, 0, 2),
    "two Dirac Q": (0, 48, 72),
    "two Dirac D": (0, 24, 36),
    "two complex doublets": (8, 0, 8),
}
B = sum(row[0] for row in UV_CONTENT.values())
F = sum(row[1] for row in UV_CONTENT.values())
W = BASE_W + sum(row[2] for row in UV_CONTENT.values())
GSTAR_UV = B + 7.0 * F / 8.0


def species_ceiling(weight: int, anchor_str: str) -> float:
    getcontext().prec = 50
    return float(Decimal(anchor_str) * (Decimal(BASE_W) / Decimal(weight)).sqrt())


LAMBDA_SP_W48 = species_ceiling(W, "4.732563972775e16")
LAMBDA_SP_CINF = species_ceiling(W, "4.7600484203797672e16")
LAMBDA_SP_TIGHT = min(LAMBDA_SP_W48, LAMBDA_SP_CINF)

# Broken Z_2-biased singlet vacuum at mu = M_S:
#   V = -m0^2 S^2/2 + lambda_S S^4/4 + mu_3 S^3/6 + t_S S
#       + (lambda_HS S^2/2 + mu_HS S) H^dag H, with t_S(M_S) = 0.
LS = float(P["lambda_S"])
MS = float(P["M_S"])
C = float(P["mu_3"])
D = float(P["mu_HS"])
LHS = math.sqrt(4.0 * LS * float(P["delta_lambda_H_reference"]))
V_TRUE = (-C / 2.0 - math.sqrt((C / 2.0) ** 2 + 8.0 * LS * MS ** 2)) / (4.0 * LS)
M0_SQ = LS * V_TRUE ** 2 + C * V_TRUE / 2.0
TRILINEAR = LHS * V_TRUE + D
KAPPA_3 = 6.0 * LS * V_TRUE + C
HIGGS_JUMP_TREE = TRILINEAR ** 2 / (2.0 * MS ** 2)
M_PQ_RADIAL = math.sqrt(2.0 * float(P["lambda_PQ"])) * float(P["f_a"])
SIN_THETA_HS = -TRILINEAR * V_EW / (MS * MS)


def digest(value) -> str:
    return hashlib.sha256(
        json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    ).hexdigest()


PARAMETER_SHA256 = digest(P)


def spectrum() -> dict:
    q_p, q_l, q_r = (P["PQ_charges"][k] for k in ("P", "D1L", "D1R"))
    anomaly = q_l - q_r
    if q_p - q_l + q_r != 0 or q_r != 0:
        raise ValueError("PQ_A mass or decay vertex forbidden")
    return {
        "UV_bosonic_dof": B,
        "UV_fermionic_dof": F,
        "W": W,
        "gstar_UV": GSTAR_UV,
        "supertrace_UV": B - F,
        "fa_GeV": float(P["f_a"]),
        "Lambda_sp_W48": LAMBDA_SP_W48,
        "Lambda_sp_Cinf": LAMBDA_SP_CINF,
        "PQ": "PQ_A",
        "E_over_N": str(Fraction(2 * 3, 9) * anomaly / anomaly),
        "N_DW": abs(anomaly),
        "additional_colored_multiplets": 0,
    }
