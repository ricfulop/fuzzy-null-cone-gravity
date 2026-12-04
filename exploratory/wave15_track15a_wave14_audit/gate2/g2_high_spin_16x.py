"""Independent check of a high-spin cap cost for Gate 2's published 4x separator on a 16x mass grid.

Gate 2 claims its 4x separator stays valid under refinement.  On the 16x grid
the spin set reaches J = 192.  This evaluates, with the independent kernels
only, the pairing of the published refine4 separator with the J = 192
same- and opposite-helicity rays at every 16x mass and the adverse cap cost
max(0, -a) * cap(J, dx, x).  Two smearing quadratures are compared.  If
Track 15B's high_spin.json is present it is read as data for comparison only.

Usage: python3 g2_high_spin_16x.py <gate2 certificate_results.json> [<track 15B high_spin.json>]
Writes gate2_high_spin_16x.json.
"""

import json
import sys
from fractions import Fraction as F
from pathlib import Path

import numpy as np

import g2_kernels as K

HERE = Path(__file__).resolve().parent
J = 192


def run(y, rule):
    p, w = K.p_quadrature() if rule == "dense" else K.p_quadrature_gate2_rule()
    phi = K.smearing_matrix(p, w)
    x, dx = K.mass_grid(16)
    a_same, a_opp = np.zeros(len(x)), np.zeros(len(x))
    for i0 in range(0, len(x), 16):
        sl = slice(i0, i0 + 16)
        a_same[sl] = (K.same_helicity_rows(x[sl], J, phi, p) @ y)[J]
        a_opp[sl] = (K.opposite_helicity_rows(x[sl], J, phi, p) @ y)[J]
    cap = K.cap(J, dx, x)
    cost_same, cost_opp = np.maximum(0, -a_same) * cap, np.maximum(0, -a_opp) * cap
    k = int(np.argmax(cost_same + cost_opp))
    return {
        "n_masses_16x": len(x), "max_spin_16x": int(max(K.spin_set(16))),
        "worst_mass_squared": float(x[k]), "worst_impact_2J_over_sqrt_x": float(2 * J / np.sqrt(x[k])),
        "cap_at_worst": float(cap[k]), "a_same_at_worst": float(a_same[k]), "a_opp_at_worst": float(a_opp[k]),
        "cost_same_at_worst": float(cost_same[k]), "cost_opp_at_worst": float(cost_opp[k]),
        "cost_both_diagonals_at_worst": float(cost_same[k] + cost_opp[k]),
        "total_J192_cost_all_masses": float((cost_same + cost_opp).sum()),
    }


def main():
    cert = json.loads(Path(sys.argv[1]).read_text())
    y = np.array([float(F(v)) for v in cert["bounds"]["refine4"]["y"]])
    out = {"spin": J, "deficit_to_beat": 0.044909408647047816, "dense_rule": run(y, "dense"),
           "gate2_rule": run(y, "gate2")}
    out["single_ray_one_diagonal_exceeds_deficit"] = out["dense_rule"]["cost_same_at_worst"] > out["deficit_to_beat"]
    if len(sys.argv) > 2 and Path(sys.argv[2]).exists():
        hs = json.loads(Path(sys.argv[2]).read_text())
        c = hs["checks"][-1]
        mine = out["dense_rule"]
        out["track15b_comparison"] = {
            "15b_mass_squared": c["mass_squared"], "15b_contracted_coefficient": c["contracted_coefficient"],
            "15b_cap": c["cap"], "15b_adverse_cost": c["adverse_cost"],
            "same_mass": abs(c["mass_squared"] - mine["worst_mass_squared"]) < 1e-9,
            "relative_difference_coefficient": (c["contracted_coefficient"] - mine["a_same_at_worst"]) / abs(mine["a_same_at_worst"]),
            "relative_difference_cap": (c["cap"] - mine["cap_at_worst"]) / mine["cap_at_worst"],
        }
    (HERE / "gate2_high_spin_16x.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
