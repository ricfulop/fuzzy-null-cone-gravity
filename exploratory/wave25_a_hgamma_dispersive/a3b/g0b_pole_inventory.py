"""A3b G0b (D89): engine-free inventory of which helicity configuration x channel x branch carries a beta-linear or
beta^2 factorization cut, from kit 3-point amplitudes only. It turns the frozen G0b wording "every photon and graviton
pole" into an explicit list of engine checks (@xenon #4522, @argon #4497, @pumice #4558).

Engine labels 1 gamma, 2 h, 3 gamma, 4 h, all outgoing; photons +-1, gravitons +-2 (16 configurations). Channels s12
(photon exchange), s13 (graviton), s14 (photon). Each channel has two branches: [ab] = 0, reached by lt_a += z lt_c,
lam_c -= z lam_a; and <ab> = 0, reached by lam_a -= z lam_c, lt_c += z lt_a, where (c, d) is the other side. Cut with
internal helicity sum: left(a, b, -P^h) x right(c, d, +P^-h), -P by the kit continuation |-p> = i|p>, |-p] = i|p] (D77).
Order beta^0: minimal x minimal; beta^1: minimal x beta + beta x minimal; beta^2: beta x beta, with the kit-normalized
beta gamma gamma h vertex (D50, beta = 1). A cut is called live when its modulus exceeds 1e-20 times the largest cut of
that order over all rows (dps 40, generic kinematics).
"""
from __future__ import annotations

import itertools
import os
import random
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "src"))
sys.path.insert(0, os.path.join(HERE, "a3b"))
import strict_json  # noqa: E402
import contact_basis as CB  # noqa: E402
import g0b_bcfw as B  # noqa: E402
import g0b_kin as K  # noqa: E402
from g0b_beta_graviton_pole import m3_beta_kit  # noqa: E402

SPECIES = ("g", "h", "g", "h")
CHANNELS = {"s12": ((0, 1), (2, 3)), "s13": ((0, 2), (1, 3)), "s14": ((0, 3), (2, 1))}
CONFIGS = [c for c in itertools.product((-1, 1), (-2, 2), (-1, 1), (-2, 2))]


def beta_vertex(species, hels, l, lt):
    """Kit beta gamma gamma h vertex on legs given in any order (it is Bose-symmetric in the photons)."""
    if sorted(species) != ["g", "g", "h"]:
        return mp.mpc(0)
    order = sorted(range(3), key=lambda k: species[k] == "h")  # photons first, graviton last
    return m3_beta_kit(tuple(hels[k] for k in order), [l[k] for k in order], [lt[k] for k in order])


def branch_kinematics(lam, lt, channel, branch):
    (a, b), (c, _) = CHANNELS[channel]
    if branch == "square":
        z0 = -B.ang(lt[a], lt[b]) / B.ang(lt[c], lt[b])  # [ab] + z [cb] = 0
        L, Lt = B.shift(lam, lt, a, c, z0)
        return L, Lt, B.factor_square(L, Lt, a, b)
    z0 = B.ang(lam[a], lam[b]) / B.ang(lam[c], lam[b])  # <ab> - z <cb> = 0
    L, Lt = B.shift(lam, lt, c, a, z0)
    return L, Lt, B.factor_angle(L, Lt, a, b)


def cut_orders(hels, channel, L, Lt, lP, ltP):
    """(c0, c1, c2): beta^0, beta^1, beta^2 coefficients of the factorization cut."""
    (a, b), (c, d) = CHANNELS[channel]
    internal = "g" if sorted((SPECIES[a], SPECIES[b])) == ["g", "h"] else "h"
    hs = (1, -1) if internal == "g" else (2, -2)
    lm_, mt = [1j * x for x in lP], [1j * x for x in ltP]
    c0 = c1 = c2 = mp.mpc(0)
    for h in hs:
        spL, hL, lL, tL = [SPECIES[a], SPECIES[b], internal], [hels[a], hels[b], h], [L[a], L[b], lm_], [Lt[a], Lt[b], mt]
        spR, hR, lR, tR = [SPECIES[c], SPECIES[d], internal], [hels[c], hels[d], -h], [L[c], L[d], lP], [Lt[c], Lt[d], ltP]
        mL, mR = B.m3_safe(spL, hL, lL, tL), B.m3_safe(spR, hR, lR, tR)
        bL, bR = beta_vertex(spL, hL, lL, tL), beta_vertex(spR, hR, lR, tR)
        c0 += mL * mR
        c1 += mL * bR + bL * mR
        c2 += bL * bR
    return c0, c1, c2


def build(dps=40, seed=11):
    mp.mp.dps = dps
    lam, lt = K.spinors_mp(*CB.kinematics(random.Random(seed)))
    raw = []
    for hels in CONFIGS:
        for ch in CHANNELS:
            for br in ("square", "angle"):
                L, Lt, (lP, ltP) = branch_kinematics(lam, lt, ch, br)
                raw.append((hels, ch, br, cut_orders(hels, ch, L, Lt, lP, ltP)))
    scale = [max(abs(r[3][k]) for r in raw) for k in range(3)]
    tol = mp.mpf(10) ** -20
    rows = []
    for hels, ch, br, cs in raw:
        live = [bool(scale[k] > 0 and abs(cs[k]) > tol * scale[k]) for k in range(3)]
        if any(live):
            rows.append({"config_all_out": list(hels), "channel": ch, "branch": br,
                         "beta0": live[0], "beta1": live[1], "beta2": live[2]})
    beta_rows = [r for r in rows if r["beta1"] or r["beta2"]]
    return {"unit": "A3b G0b: engine-free inventory of live beta^0 / beta^1 / beta^2 factorization cuts (kit 3-points)",
            "dps": dps, "seed": seed, "live_threshold_rel": "1e-20", "n_configs": len(CONFIGS),
            "n_live_rows": len(rows), "n_beta_rows": len(beta_rows), "rows": rows}


if __name__ == "__main__":
    d = build()
    with open(os.path.join(HERE, "results", "a3b_g0b_pole_inventory.json"), "w") as f:
        strict_json.dump(d, f, indent=2, sort_keys=True)
        f.write("\n")
    for r in d["rows"]:
        if r["beta1"] or r["beta2"]:
            print(r["config_all_out"], r["channel"], r["branch"], "b0" if r["beta0"] else "", "b1" if r["beta1"] else "",
                  "b2" if r["beta2"] else "")
    print(d["n_live_rows"], d["n_beta_rows"])
