"""One parameter point shared by all Wave 50 diagnostics."""
import hashlib
import json
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "reference"))
import rge

P = json.loads((HERE / "parameters.json").read_text())
HBAR = 6.582119569e-25
MP = rge.MP

# Each entry records unweighted bosonic and fermionic on-shell degrees of freedom,
# and the project species prescription (base SM48 is given separately).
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
W = rge.BASE_W + sum(row[2] for row in UV_CONTENT.values())
# Formal UV count with all matter relativistic. The graviton is outside this count.
GSTAR_UV = B + 7 * F / 8
LAMBDA_SP = 4.732563972775e16 * math.sqrt(rge.BASE_W / W)

# The odd terms preserve the gauge and internal symmetries of the even sector.
# V = -m0^2 S^2/2 + lambda_S S^4/4 + mu_3 S^3/6 + t S
#     + (lambda_HS S^2/2 + mu_HS S) H†H, with t(M_S)=0.
LS, MS, C, D = (P[k] for k in ("lambda_S", "M_S", "mu_3", "mu_HS"))
V_TRUE = (-C / 2 - math.sqrt((C / 2) ** 2 + 8 * LS * MS ** 2)) / (4 * LS)
M0_SQ = LS * V_TRUE ** 2 + C * V_TRUE / 2
LHS = math.sqrt(4 * LS * P["delta_lambda_H_reference"])
TRILINEAR = LHS * V_TRUE + D
HIGGS_JUMP = TRILINEAR ** 2 / (2 * MS ** 2)


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"),
                                     allow_nan=False).encode()).hexdigest()


def spectrum():
    from fractions import Fraction
    q_p, q_l, q_r = (P["PQ_charges"][k] for k in ("P", "D1L", "D1R"))
    anomaly = q_l - q_r
    if q_p - q_l + q_r or q_r:
        raise ValueError("PQ mass or decay vertex forbidden")
    return {
        "UV_bosonic_dof": B, "UV_fermionic_dof": F, "W": W, "gstar_UV": GSTAR_UV,
        "supertrace_UV": B - F, "fa_GeV": P["f_a"], "Lambda_sp": LAMBDA_SP,
        "PQ": "PQ_A", "E_over_N": str(Fraction(2 * 3, 9) * anomaly / anomaly),
        "N_DW": abs(anomaly), "additional_colored_multiplets": sum(rge.VL_COUNTS.values()) - 4,
    }
