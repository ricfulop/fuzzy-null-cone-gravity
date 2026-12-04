"""Flux data of the frozen cosets (21C f82aad1 F001, F006, tier A witnesses) and E7 conventions.

Vertical flux G_vert = sum_{i,a} phi_{i a} D_i ^ pi^* D_a with i over the seven Cartan divisors
in the labelling of arXiv:2401.00040 Fig. 1 (chain 1-2-3-4-5-6, node 7 on node 3) and a over
(sigma, E1, E2, F) = (F_sigma, F_E1, F_E2, F_F) = toric (u6, u4, u5, u3). Ansatz F001:
phi_1 = 2n, phi_2 = 4n, phi_3 = 6n, phi_4 = 5n, phi_7 = 3n; phi_5, phi_6 free.
Remainder flux G_rem = sum_i r_i D_i ^ (x3 - x4), r = (2,4,6,4,2,1,3) (C_rem^2 = -2 in Sigma).
"""
from __future__ import annotations

from fractions import Fraction as Fr

H = Fr(1, 2)
EDGES = [(1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (3, 7)]
CARTAN = [[0] * 7 for _ in range(7)]
for _i in range(7):
    CARTAN[_i][_i] = 2
for _a, _b in EDGES:
    CARTAN[_a - 1][_b - 1] = CARTAN[_b - 1][_a - 1] = -1
# affine E7: node 0 attached to node 1 (end of the length-2 arm); marks
AFF_EDGES = EDGES + [(0, 1)]
MARKS = {0: 1, 1: 2, 2: 3, 3: 4, 4: 3, 5: 2, 6: 1, 7: 2}

BASE_A = ("u6", "u4", "u5", "u3")          # (sigma, E1, E2, F)
R_REM = (2, 4, 6, 4, 2, 1, 3)

COSETS = {
    "P0": {"n": (0, -3 * H, 0, 3 * H), "phi5": (0, -5, 2, 3), "phi6": (1, -7 * H, 1, -H), "copy": "A"},
    "B45": {"n": (0, -H, 2, -3 * H), "phi5": (-1, -1, 6, -1), "phi6": (0, -5 * H, 5, 3 * H), "copy": "B"},
    "C45": {"n": (0, -H, 2, -3 * H), "phi5": (-1, -1, 6, -1), "phi6": (-1, 3 * H, 1, -5 * H), "copy": "C"},
}
HALF_SQUARES_FROZEN = {"P0": 32, "B45": 45, "C45": 45}
REMAINDER_HALF_SQUARE_FROZEN = 4


def flux_matrix(n, phi5, phi6, **_):
    n = [Fr(x) for x in n]
    return [[2 * x for x in n], [4 * x for x in n], [6 * x for x in n], [5 * x for x in n],
            [Fr(x) for x in phi5], [Fr(x) for x in phi6], [3 * x for x in n]]


def c_phi(phi):
    return [[sum(CARTAN[i][j] * phi[j][a] for j in range(7)) for a in range(4)] for i in range(7)]
