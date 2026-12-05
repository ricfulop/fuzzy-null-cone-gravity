"""Wave 25 lane C1, P4b checks Y1-Y3 (frozen in design_gate_p5.json) on the dP2 witness.

Classes on S = dP2, tuple (a, b1, b2) = a h - b1 E1 - b2 E2 (from p3/p4 results):
  T (10, b1 = 0) = 2h - E1 - E2;  beta0|_S = 5h - 2E1 - 2E2;  gamma1|_S = 8h - 3E1 - 3E2;
  C_H = 13h - 5E1 - 5E2 = C1 + C2 with C1 = E1, C2 = 13h - 6E1 - 5E2;  5bar_M = 8h - 3E1 - 3E2.
E6-like points b1 = beta0 = 0 (10 10 5_H, 1408.6831 p. 24) number T.beta0; SO(12) points
b1 = gamma1 = 0 (10bar 5_H 5_M) number T.gamma1; they exhaust T.C_H (Koszul, generic).
Transversality of C_H and 5bar_M at the SO(12) points (multiplicity 1, generic gradients) is an
assumption recorded in the output; SU(7) points = C_H.M - #SO12.
"""
import json


def dot(x, y):
    return x[0] * y[0] - x[1] * y[1] - x[2] * y[2]


T = (2, 1, 1)
BETA0 = (5, 2, 2)
GAMMA1 = (8, 3, 3)
CH = (13, 5, 5)
C1 = (0, -1, 0)
C2 = (13, 6, 5)
M5 = (8, 3, 3)


def h0_nef(D):
    return 1 + (dot(D, D) + dot(D, (3, 1, 1))) // 2


def run():
    r = {}
    r["n_E6"] = dot(T, BETA0)
    r["n_SO12"] = dot(T, GAMMA1)
    r["T_dot_CH"] = dot(T, CH)
    r["partition_ok"] = r["n_E6"] + r["n_SO12"] == r["T_dot_CH"]
    r["T_dot_C1"] = dot(T, C1)
    r["T_dot_C2"] = dot(T, C2)
    # Y1: the single 10-curve point on C1 is tuned to be an E6 point (one linear condition on
    # beta0 restricted to C1 ~ P1 of degree beta0.C1); C2 then carries the other E6 points.
    r["beta0_deg_on_C1"] = dot(BETA0, C1)
    r["Y1_E6_on_C1"] = 1
    r["Y1_E6_on_C2"] = r["n_E6"] - 1
    r["Y1_dim_C2_ge_points"] = h0_nef(C2) - 1 >= r["Y1_E6_on_C2"]
    # Y2: SO(12) points all on C2 (C1 meets T only at the tuned E6 point)
    r["Y2_SO12_on_C1"] = 0
    r["Y2_SO12_on_C2"] = r["n_SO12"]
    # Y3: SU(7) points (1 5_H 5bar_M): C_H.M minus SO(12) points, split by component
    r["CH_dot_M"] = dot(CH, M5)
    r["n_SU7_total"] = r["CH_dot_M"] - r["n_SO12"]
    r["Y3_SU7_on_C1"] = dot(C1, M5)
    r["Y3_SU7_on_C2"] = dot(C2, M5) - r["n_SO12"]
    r["assumption"] = "C_H and 5bar_M meet transversally at each SO(12) point"
    r["verdict"] = {
        "Y1": "PASS: H_u = C1 carries one E6 (top Yukawa, rank 1 at tree level)",
        "Y2": "PASS: H_d = C2 carries all 10 SO(12) down-type points",
        "Y3": "C1 carries 3 SU(7) points: H_u L N Dirac neutrino couplings exist",
    }
    return r


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
