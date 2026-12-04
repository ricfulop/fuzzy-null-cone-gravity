"""Model input of Kappl et al., arXiv:1012.4574v1, transcribed by the auditor from the rendered
PDF (sha256 13bac25b3cc57564a044b4f2b8a6268470f248db18bb360d5da279c1d58fd7cf), App. E,
Eqs. (E.1)-(E.5), (3.12), and the VEV data of Eq. (3.2), (D.3), (D.8).  Page numbers are the
printed ones.
"""
from fractions import Fraction as Fr

h = Fr(1, 2)
q = Fr(1, 4)

# (E.1a), (E.1b), p. 20
V1 = (-h, -h, 0, 0, 0, 0, 0, 0) + (0,) * 8
V2 = (0, h, -h, 0, 0, 0, 0, 0) + (0,) * 8
v1 = (0, h, -h)
v2 = (-h, 0, h)

# (E.2a)-(E.2e), p. 21
W1 = (0,) * 16
W3 = (3 * h, h, h, h, h, h, h, -h) + (0, 0, h, h, h, h, 1, 1)
W5 = (-7 * q, 7 * q, -q, -3 * q, q, q, q, -3 * q) + (-3 * q, 5 * q, -5 * q, -5 * q, q, q, -3 * q, 5 * q)
W6 = (3 * h, h, -3 * h, -h, -h, -3 * h, h, h) + (-3 * h, -h, -h, 3 * h, -3 * h, -h, -3 * h, 3 * h)
W2 = W6
W4 = W6
WILSON = {1: W1, 2: W2, 3: W3, 4: W4, 5: W5, 6: W6}
# (E.3)-(E.4): tau = (e2+e4+e6)/2 with embedding W = (W2+W4+W6)/2 = (3/2) W2
WFREE = tuple(Fr(3, 2) * x for x in W2)
# (E.5): anomalous space-group element (k,l;n1..n6) = (0,0;0,0,1,0,0,0) -> t_anom ~ W3 mod lattice
G_ANOM_N = {3: 1}
# (3.12), p. 11
T_X = (4, 0, 10, -10, -10, -10, -10, -10) + (-10, 0, 5, 5, -5, 15, -10, 0)

# VEV support, Eq. (3.2) p. 6, with components from (D.3) p. 17-18 and (D.8) p. 18.
VEV_SINGLETS = ['phi%d' % i for i in range(1, 15)]
VEV_X = {'x1': [3], 'x2': [2], 'x3': [1], 'x4': [2], 'x5': [2],
         'xb1': [3], 'xb3': [2], 'xb4': [2], 'xb5': [2]}
VEV_Y = {'y3': [2], 'y4': [1], 'y5': [1, 2], 'y6': [1, 2]}
