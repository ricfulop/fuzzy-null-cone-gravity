"""Model input of Kappl et al., arXiv:1012.4574v1, App. E, Eqs. (E.1)-(E.5) and (3.12).

Transcribed by Audit X24B from the alphaXiv full-text extraction of the paper
(read 2026-12-04).  No code of Track 24B, Audit X23F, Track 23F, Track 23D or
Audit X23D is imported by this module.
"""
from fractions import Fraction as F

H = F(1, 2)
Q = F(1, 4)


def v16(a, b):
    return tuple(F(x) for x in a) + tuple(F(x) for x in b)


# (E.1a), (E.1b): orbifold shifts; twists v1, v2 on the three complex planes
V1 = v16([-H, -H, 0, 0, 0, 0, 0, 0], [0] * 8)
V2 = v16([0, H, -H, 0, 0, 0, 0, 0], [0] * 8)
TWIST1 = (F(0), H, -H)
TWIST2 = (-H, F(0), H)

# (E.2a)-(E.2e): discrete Wilson lines along e_1 .. e_6
W1 = v16([0] * 8, [0] * 8)
W3 = v16([3 * H, H, H, H, H, H, H, -H], [0, 0, H, H, H, H, 1, 1])
W5 = v16([-7 * Q, 7 * Q, -Q, -3 * Q, Q, Q, Q, -3 * Q],
         [-3 * Q, 5 * Q, -5 * Q, -5 * Q, Q, Q, -3 * Q, 5 * Q])
W6 = v16([3 * H, H, -3 * H, -H, -H, -3 * H, H, H],
         [-3 * H, -H, -H, 3 * H, -3 * H, -H, -3 * H, 3 * H])
W2 = W6
W4 = W6
WILSON = {1: W1, 2: W2, 3: W3, 4: W4, 5: W5, 6: W6}

# (E.3), (E.4): freely acting Z2, tau = (e2 + e4 + e6)/2, embedding (W2 + W4 + W6)/2
W_FREE = tuple(F(3, 2) * x for x in W2)

# (E.5): anomalous space-group element (k, l; n1..n6) = (0, 0; 0, 0, 1, 0, 0, 0)
G_ANOM = {"k": 0, "l": 0, "n": (0, 0, 1, 0, 0, 0)}

# (3.12): the U(1)_X generator used in q_Z4R = q_X + R_2 + 2 n_3
T_X = v16([4, 0, 10, -10, -10, -10, -10, -10], [-10, 0, 5, 5, -5, 15, -10, 0])

# Hypercharge direction as printed in Table E.2 (minus the standard Y under the E.1 names,
# Audit X23D erratum-50 convention); only its span is used to identify fields.
Y_PRINTED = v16([0, 0, 0, H, H, F(-1, 3), F(-1, 3), F(-1, 3)], [0] * 8)
