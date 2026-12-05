"""Wave 25 lane A, unit A1: tree-level graviton/photon amplitude kit (minimal coupling).

Conventions (all outgoing, four dimensions, kappa/2 = 1 unless stated):
  p_{a adot} = lambda_a lambdatilde_adot,  <ij> = l_i1 l_j2 - l_i2 l_j1,
  [ij] = lt_i1 lt_j2 - lt_i2 lt_j1,  s_ij = (p_i + p_j)^2 = <ij>[ij] (mostly-minus metric).
  Incoming momenta use |-p> = i|p>, |-p] = i|p].

Species: 'h' (graviton, |helicity| 2) and 'g' (photon, |helicity| 1).
Three-point minimal couplings (unique by little group + dimension):
  sum h < 0 : M3 = (kappa/2) <12>^(h3-h1-h2) <23>^(h1-h2-h3) <31>^(h2-h3-h1)
  sum h > 0 : M3 = (kappa/2) [12]^(h1+h2-h3) [23]^(h2+h3-h1) [31]^(h3+h1-h2)
allowed only for species {h,h,h} or {g,g,h} with |sum h| = 2 (one universal coupling),
times a vertex sign ETA_PHOTON = -1
ETA_FERMION = 1
ETA_FERMION_ANTI_MHV = -1 on {g,g,h}.  That sign is a phase convention: with it,
every channel of every amplitude below obeys the single rule
    <ij>[ji] M4 -> sum_X phi_X M3(i,j,X) M3(-X,k,m)   as  s_ij -> 0,
with phi_X = 1 for bosonic X and phi_X = i^(-2 h_X) for an internal fermion (h_X its
helicity as outgoing from the left vertex).  Helicity-1/2 fermions ('f') carry the same
universal coupling; the anti-MHV ffh vertex has the extra sign ETA_FERMION_ANTI_MHV = -1.
and all four elastic helicity-preserving forward limits equal +(kappa/2)^2 s^2/(-t)
(universal attraction = equivalence principle), both checked in tests/test_treekit.py.

Four-point formulas under test (amp4 below), s = s12, t = s13, u = s14 in the labelling given.
"""
from __future__ import annotations

import itertools
from fractions import Fraction

import mpmath as mp

HALF = Fraction(1, 2)
HEL = {"h": (2, -2), "g": (1, -1), "f": (HALF, -HALF)}
ETA_PHOTON = -1
ETA_FERMION = 1
ETA_FERMION_ANTI_MHV = -1


def ang(l, i, j):
    return l[i][0] * l[j][1] - l[i][1] * l[j][0]


def sq(lt, i, j):
    return lt[i][0] * lt[j][1] - lt[i][1] * lt[j][0]


def mand(l, lt, i, j):
    return ang(l, i, j) * sq(lt, i, j)


def m3(species, hels, l, lt):
    """Minimal three-point amplitude, kappa/2 = 1. l, lt: lists of three 2-spinors."""
    sp = sorted(species)
    if sp not in (["h", "h", "h"], ["g", "g", "h"], ["f", "f", "h"]):
        return mp.mpc(0)
    h1, h2, h3 = hels
    tot = h1 + h2 + h3
    if abs(tot) != 2:
        return mp.mpc(0)
    eta = {"g": ETA_PHOTON, "f": ETA_FERMION}.get(sp[0], 1)
    if tot < 0:
        e = [_int(h3 - h1 - h2), _int(h1 - h2 - h3), _int(h2 - h3 - h1)]
        a12, a23, a31 = ang(l, 0, 1), ang(l, 1, 2), ang(l, 2, 0)
        return eta * a12 ** e[0] * a23 ** e[1] * a31 ** e[2]
    if sp[0] == "f":
        eta *= ETA_FERMION_ANTI_MHV
    e = [_int(h1 + h2 - h3), _int(h2 + h3 - h1), _int(h3 + h1 - h2)]
    s12, s23, s31 = sq(lt, 0, 1), sq(lt, 1, 2), sq(lt, 2, 0)
    return eta * s12 ** e[0] * s23 ** e[1] * s31 ** e[2]


def _int(x):
    assert Fraction(x).denominator == 1, x
    return int(x)


# ---------------------------------------------------------------------------
# Four-point amplitudes (minimal coupling, tree).  Canonical forms are written for a
# canonical labelling; amp4 permutes a general request onto them.
#   HH  : M(1h-,2h-,3h+,4h+) = <12>^4 [34]^4 / (s t u)
#   GG  : M(1g-,2g-,3g+,4g+) = <12>^2 [34]^2 s / (t u)        (graviton exchange)
#   GH  : M(1g-,2h-,3g+,4h+) = - <12>^4 [14]^2 [34]^2 / (s t u) (gravitational Compton)
# The overall signs are fitted nowhere: they are tested against factorization (exact
# universal three-point products) and against the Minkowski forward limit
# M -> (kappa/2)^2 s^2/(-t) in tests/test_treekit.py.
# ---------------------------------------------------------------------------

def _hh(l, lt, a, b, c, d):
    s, t, u = mand(l, lt, a, b), mand(l, lt, a, c), mand(l, lt, a, d)
    return ang(l, a, b) ** 4 * sq(lt, c, d) ** 4 / (s * t * u)


def _gg(l, lt, a, b, c, d):
    s, t, u = mand(l, lt, a, b), mand(l, lt, a, c), mand(l, lt, a, d)
    return ang(l, a, b) ** 2 * sq(lt, c, d) ** 2 * s / (t * u)


def _gh(l, lt, a, b, c, d):
    # a = g-, b = h-, c = g+, d = h+
    s, t, u = mand(l, lt, a, b), mand(l, lt, a, c), mand(l, lt, a, d)
    return -ang(l, a, b) ** 4 * sq(lt, a, d) ** 2 * sq(lt, c, d) ** 2 / (s * t * u)


def _fh(l, lt, a, b, c, d):
    # a = f-, b = h-, c = f+, d = h+  (gravitational Compton of a helicity-1/2 fermion)
    s, t, u = mand(l, lt, a, b), mand(l, lt, a, c), mand(l, lt, a, d)
    return SIGMA_FH * ang(l, a, b) ** 4 * sq(lt, a, d) ** 3 * sq(lt, c, d) / (s * t * u)


def _fg(l, lt, a, b, c, d):
    # a = f-, b = g-, c = f+, d = g+  (neutral fermion, graviton exchange in the f-f channel)
    return SIGMA_FG * ang(l, a, b) ** 2 * sq(lt, a, d) * sq(lt, c, d) / mand(l, lt, a, c)


SIGMA_FH = 1
SIGMA_FG = 1


def amp4(species, hels, l, lt):
    """Tree four-point amplitude for any species/helicity assignment (kappa/2 = 1).

    Returns 0 for assignments whose every factorization channel vanishes (proved in tests:
    no polynomial term of mass dimension 2 has the required little-group weights).
    """
    idx = range(4)
    if "f" in species:
        return _amp4_fermion(species, hels, l, lt)
    neg = [i for i in idx if hels[i] < 0]
    pos = [i for i in idx if hels[i] > 0]
    if len(neg) != 2 or len(pos) != 2:
        return mp.mpc(0)
    nsp = sorted(species[i] for i in neg)
    psp = sorted(species[i] for i in pos)
    if nsp != psp:
        return mp.mpc(0)
    if nsp == ["h", "h"]:
        return _hh(l, lt, neg[0], neg[1], pos[0], pos[1])
    if nsp == ["g", "g"]:
        return _gg(l, lt, neg[0], neg[1], pos[0], pos[1])
    # one photon and one graviton on each helicity side
    a = next(i for i in neg if species[i] == "g")
    b = next(i for i in neg if species[i] == "h")
    c = next(i for i in pos if species[i] == "g")
    d = next(i for i in pos if species[i] == "h")
    return _gh(l, lt, a, b, c, d)


def _amp4_fermion(species, hels, l, lt):
    fs = [i for i in range(4) if species[i] == "f"]
    if len(fs) != 2:
        return mp.mpc(0)  # four-fermion and odd-fermion assignments: out of scope / zero
    a = next((i for i in fs if hels[i] < 0), None)
    c = next((i for i in fs if hels[i] > 0), None)
    bos = [i for i in range(4) if i not in fs]
    b = next((i for i in bos if hels[i] < 0), None)
    d = next((i for i in bos if hels[i] > 0), None)
    if None in (a, b, c, d) or species[b] != species[d]:
        return mp.mpc(0)
    return (_fh if species[b] == "h" else _fg)(l, lt, a, b, c, d)


# ---------------------------------------------------------------------------
# Kinematics
# ---------------------------------------------------------------------------

def _solve_two(l, lt, k, m, mode):
    """Fill lt[k], lt[m] (mode 'lt') or l[k], l[m] (mode 'l') by momentum conservation."""
    others = [i for i in range(4) if i not in (k, m)]
    K = [[sum(l[i][a] * lt[i][b] for i in others) for b in range(2)] for a in range(2)]
    if mode == "lt":
        # l_k lt_k + l_m lt_m = -K ; contract with eps l_m on the left: <m k> lt_k = -<m|K
        akm = l[m][0] * l[k][1] - l[m][1] * l[k][0]
        lt[k] = [-(l[m][0] * K[1][b] - l[m][1] * K[0][b]) / akm for b in range(2)]
        amk = -akm
        lt[m] = [-(l[k][0] * K[1][b] - l[k][1] * K[0][b]) / amk for b in range(2)]
    else:
        skm = lt[m][0] * lt[k][1] - lt[m][1] * lt[k][0]
        l[k] = [-(K[a][1] * lt[m][0] - K[a][0] * lt[m][1]) / skm for a in range(2)]
        smk = -skm
        l[m] = [-(K[a][1] * lt[k][0] - K[a][0] * lt[k][1]) / smk for a in range(2)]
    return l, lt


def _rnd(rng):
    return mp.mpc(rng.uniform(-1, 1), rng.uniform(-1, 1))


def kin_degenerate(rng, i, j, kind, eps):
    """Complex 4-pt kinematics with <ij> (kind 'ang') or [ij] (kind 'sq') proportional to eps."""
    l = [[_rnd(rng), _rnd(rng)] for _ in range(4)]
    lt = [[_rnd(rng), _rnd(rng)] for _ in range(4)]
    eta = [_rnd(rng), _rnd(rng)]
    k, m = [x for x in range(4) if x not in (i, j)]
    if kind == "ang":
        l[j] = [l[i][0] + eps * eta[0], l[i][1] + eps * eta[1]]
        l, lt = _solve_two(l, lt, k, m, "lt")
    else:
        lt[j] = [lt[i][0] + eps * eta[0], lt[i][1] + eps * eta[1]]
        l, lt = _solve_two(l, lt, k, m, "l")
    return l, lt


def residue(species, hels, l, lt, i, j, kind):
    """Sum over internal states of M3(i,j,X) M3(Y,k,m) at exactly degenerate kinematics."""
    k, m = [x for x in range(4) if x not in (i, j)]
    if kind == "ang":
        lp, ltp = l[i], [lt[i][0] + lt[j][0], lt[i][1] + lt[j][1]]
        assert abs(ang(l, i, j)) < mp.mpf(10) ** (-mp.mp.dps + 10)
    else:
        lp, ltp = [l[i][0] + l[j][0], l[i][1] + l[j][1]], lt[i]
        assert abs(sq(lt, i, j)) < mp.mpf(10) ** (-mp.mp.dps + 10)
    I = mp.mpc(0, 1)
    lX, ltX = [I * lp[0], I * lp[1]], [I * ltp[0], I * ltp[1]]  # momentum -P
    lY, ltY = lp, ltp  # momentum +P
    tot = mp.mpc(0)
    for sx in ("h", "g", "f"):
        for hx in HEL[sx]:
            left = m3([species[i], species[j], sx], [hels[i], hels[j], hx],
                      [l[i], l[j], lX], [lt[i], lt[j], ltX]) if not _deg3(kind, hx, hels[i], hels[j], "L") else mp.mpc(0)
            right = m3([sx, species[k], species[m]], [-hx, hels[k], hels[m]],
                       [lY, l[k], l[m]], [ltY, lt[k], lt[m]]) if not _deg3(kind, -hx, hels[k], hels[m], "R") else mp.mpc(0)
            phase = (mp.mpc(0, 1) ** _int(-2 * hx)) if sx == "f" else 1
            tot += phase * left * right
    return tot


def _deg3(kind, hx, ha, hb, side):
    """On the degenerate side the 3-pt of the vanishing-bracket type is identically zero."""
    tot = hx + ha + hb
    if side == "L":
        # left: angle-degenerate kills MHV-type (tot<0); square-degenerate kills tot>0
        return (kind == "ang" and tot < 0) or (kind == "sq" and tot > 0)
    # right side has the complementary degeneracy
    return (kind == "ang" and tot > 0) or (kind == "sq" and tot < 0)


def physical_kinematics(E, theta, phi=0.3):
    """2->2 Minkowski kinematics in the CM frame; legs 1,2 incoming (crossed spinors), 3,4 out."""
    def spinor(En, th, ph):
        # null p = En (1, sin th cos ph, sin th sin ph, cos th); north chart for th < pi/2,
        # south chart otherwise (both regular, continuous within each hemisphere).
        pz = En * mp.cos(th)
        px, py = En * mp.sin(th) * mp.cos(ph), En * mp.sin(th) * mp.sin(ph)
        if th < mp.pi / 2:
            r = mp.sqrt(En + pz)
            lam = [r, (px + 1j * py) / r]
        else:
            r = mp.sqrt(En - pz)
            lam = [(px - 1j * py) / r, r]
        return lam, [mp.conj(lam[0]), mp.conj(lam[1])]
    I = mp.mpc(0, 1)
    l1, lt1 = spinor(E, mp.mpf(0), 0)  # along +z
    l2, lt2 = spinor(E, mp.pi, 0)
    l3, lt3 = spinor(E, theta, phi)
    l4, lt4 = spinor(E, mp.pi - theta, phi + mp.pi)
    l = [[I * x for x in l1], [I * x for x in l2], l3, l4]
    lt = [[I * x for x in lt1], [I * x for x in lt2], lt3, lt4]
    return l, lt


def all_assignments(alphabet="hg", max_fermions=4):
    out = []
    for species in itertools.product(alphabet, repeat=4):
        if species.count("f") > max_fermions:
            continue
        for hels in itertools.product(*[HEL[s] for s in species]):
            out.append((list(species), list(hels)))
    return out
