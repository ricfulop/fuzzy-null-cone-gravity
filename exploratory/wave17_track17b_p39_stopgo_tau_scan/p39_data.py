"""Pinned P39 data (same sections as Wave 16 Track 16A / audit X16A).

Provenance: rays, Stanley-Reisner ideal and Cox grading of arXiv:2102.10115
(B.46)-(B.47), as transcribed in Wave 16 Track 16A toric_core.py (commit ddc1b73)
and audit X16A flux.py (commit 6a4e603); copied here as data, re-checked below.
The F11 fibre data are arXiv:1408.4808 / 1903.00009 as used in 16A.
1-based divisor names D1..D11 are kept; Python lists are 0-based.
"""
from itertools import combinations

P39_RAYS = [(1, 0, 0), (0, 1, 0), (-1, 2, 0), (0, 0, 1), (0, -1, 2), (0, -2, 3),
            (0, 1, -1), (0, -1, 1), (0, 1, -2), (0, 0, -1), (0, 1, -3)]
P39_SR = [(8, 11), (7, 11), (6, 11), (5, 11), (4, 11), (2, 11), (9, 10), (7, 10),
          (6, 10), (5, 10), (4, 10), (2, 10), (8, 9), (6, 9), (5, 9), (4, 9),
          (2, 9), (7, 8), (5, 8), (4, 8), (2, 8), (6, 7), (5, 7), (4, 7), (4, 6),
          (2, 6), (2, 5), (1, 3)]
P39_GRADING = [
    [1, -2, 1, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, 1, 0, -2, 1, 0, 0, 0, 0, 0, 0],
    [0, 2, 0, -3, 0, 1, 0, 0, 0, 0, 0],
    [0, -1, 0, 1, 0, 0, 1, 0, 0, 0, 0],
    [0, 1, 0, -1, 0, 0, 0, 1, 0, 0, 0],
    [0, -1, 0, 2, 0, 0, 0, 0, 1, 0, 0],
    [0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 0],
    [0, -1, 0, 3, 0, 0, 0, 0, 0, 0, 1],
]
# 16A tau_* point in the Picard basis (D1, D5, D6, D7, D8, D9, D10, D11)
P39_16A_J = (1, 1, 3, 1, 3, 3, 4, 6)
P39_16A_BASIS = (1, 5, 6, 7, 8, 9, 10, 11)


def p39_cones():
    """Maximal cones (0-based triples) of the pinned fan: SR-free triples."""
    sr = {frozenset((a - 1, b - 1)) for a, b in P39_SR}
    return [c for c in combinations(range(11), 3)
            if all(frozenset(p) not in sr for p in combinations(c, 2))]


def check_grading():
    for row in P39_GRADING:
        for k in range(3):
            assert sum(q * v[k] for q, v in zip(row, P39_RAYS)) == 0
    return True
