"""A3b G0b (D64, prepared): beta-split residue of the mp engine on the photon pole s12 = 0, vs kit 3-point cuts.

Engine labels 1 gamma, 2 h, 3 gamma, 4 h, all outgoing; elastic configuration (-1, -2, +1, +2). The pole s12 = 0 is
photon exchange between (gamma1, h2) and (gamma3, h4). Shift [1,3> (lt1 += z lt3, lam3 -= z lam1) gives
s12(z) = <12>([21] + z [23]) and reaches [12] = 0 (square branch on the left, angle branch on the right).
Helicity selection, internal photon P (left outgoing -P, right outgoing +P):
  left minimal (g1-, h2-, P+) x right minimal (g3+, h4+, -P-)  -> beta^0
  left beta    (g1-, P-, h2-) x right beta    (g3+, -P+, h4+)  -> beta^2
  mixed terms need a minimal gamma gamma h vertex with equal photon helicities -> 0, so no beta-linear part.
Checks: (R(1) - R(-1))/2 = 0; R(0) * (-8) = minimal cut / (ds12/dz); (R(1) + R(-1) - 2 R(0))/2 * (-8) = c2 * beta-cut
/ (ds12/dz) with c2 reported and compared with c_common^2 from the graviton record, not with a hard-coded +1: c = +-1
real is the expected outcome, not a premise (a phase convention could give +-i, c^2 = -1). This pole fixes c^2 only;
the sign of c comes from the graviton-pole beta-linear residue (@helix #3005, #3029). The beta 3-point in kit normalization is the
D50 form. Writes results/a3b_g0b_beta_photon_pole.json. Untracked, single thread; run only under the #668 load guard.
"""
from __future__ import annotations

import os
import random
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "src"))
sys.path.insert(0, os.path.join(HERE, "a3b"))
import strict_json  # noqa: E402
import compton_feynman_mp as M  # noqa: E402
import contact_basis as CB  # noqa: E402
import g0b_bcfw as B  # noqa: E402
import g0b_kin as K  # noqa: E402
from g0b_beta_graviton_pole import m3_beta_kit  # noqa: E402

HELS = (-1, -2, 1, 2)


def cuts(L, Lt, lP, ltP):
    """Minimal and beta (beta = 1) photon-exchange cuts: sum over internal photon helicity h of left(1, 2, -P^h) x
    right(3, 4, +P^-h); minimal uses kit m3 for (g, h, g); beta uses m3_beta_kit on (gamma, gamma, h) ordering."""
    mt = [-x for x in ltP]
    cmin, cbeta = mp.mpc(0), mp.mpc(0)
    for h in (1, -1):
        lm = B.m3_safe(["g", "h", "g"], [HELS[0], HELS[1], h], [L[0], L[1], lP], [Lt[0], Lt[1], mt])
        rm = B.m3_safe(["g", "h", "g"], [HELS[2], HELS[3], -h], [L[2], L[3], lP], [Lt[2], Lt[3], ltP])
        cmin += lm * rm
        lb = m3_beta_kit((HELS[0], h, HELS[1]), [L[0], lP, L[1]], [Lt[0], mt, Lt[1]])
        rb = m3_beta_kit((HELS[2], -h, HELS[3]), [L[2], lP, L[3]], [Lt[2], ltP, Lt[3]])
        cbeta += lb * rb
    return cmin, cbeta


def build(dps=30, seed=11, rel_r="1e-5"):
    E, _ = M.build()
    mp.mp.dps = dps
    lam, lt = K.spinors_mp(*CB.kinematics(random.Random(seed)))
    sp = ("g", "h", "g", "h")
    z0 = -B.ang(lt[1], lt[0]) / B.ang(lt[1], lt[2])  # [21] + z [23] = 0 with ang(x, y) = [xy]

    def refs(a, b):
        return [(a[(k + 1) % 4], b[(k + 1) % 4]) for k in range(4)]

    def kin(z):
        return B.shift(lam, lt, 0, 2, z)
    L, Lt = kin(z0)
    lP, ltP = B.factor_square(L, Lt, 0, 1)
    dsdz = B.ang(lam[0], lam[1]) * B.ang(lt[1], lt[2])
    R = {}
    for b in (-1, 0, 1):
        E.BETA = mp.mpf(b)

        def amp(z):
            a, t = kin(z)
            return E.amplitude_ext(B.externals(sp, HELS, a, t, refs(a, t)))
        R[b] = B.residue(amp, z0, abs(z0) * mp.mpf(rel_r), N=8)
    E.BETA = mp.mpf(0)
    cmin, cbeta = cuts(L, Lt, lP, ltP)
    lin = (R[1] - R[-1]) / 2
    quad = (R[1] + R[-1] - 2 * R[0]) / 2
    r0 = R[0] * -8 / (cmin / dsdz)
    c2 = quad * -8 / (cbeta / dsdz)
    tol = mp.mpf(10) ** -20
    with open(os.path.join(HERE, "results", "a3b_g0b_beta_graviton_pole.json")) as f:
        grav = strict_json.load(f)
    c_grav = mp.mpc(mp.mpf(grav["rows"][0]["c_real"]), mp.mpf(grav["rows"][0]["c_imag"]))
    return {"unit": "A3b G0b: beta-split photon-pole residue (elastic) vs kit cuts", "dps": dps, "seed": seed,
            "config_all_out": list(HELS), "shift": "[1,3>", "pole": "s12 = 0 ([12] = 0)",
            "circle_radius_rel": rel_r, "pole_bracket_abs": mp.nstr(abs(B.ang(Lt[0], Lt[1])), 5),
            "beta0_ratio_minus_1_abs": mp.nstr(abs(r0 - 1), 5),
            "beta_linear_rel": mp.nstr(abs(lin) / abs(quad), 5),
            "c2_real": mp.nstr(mp.re(c2), 25), "c2_imag": mp.nstr(mp.im(c2), 5),
            "c_graviton_record": mp.nstr(c_grav, 25), "c2_minus_c_graviton_sq_abs": mp.nstr(abs(c2 - c_grav ** 2), 5),
            # three separately falsifiable statements (@helix #3029): beta^0 match, no beta-linear part, c2 = c_grav^2 with
            # Im c2 = 0 (c real); the graviton record's own precision (D64: 2e-19) bounds the c2 comparison
            "pass_1e-20": bool(abs(r0 - 1) < tol and abs(lin) < tol * abs(quad) and abs(mp.im(c2)) < tol),
            "c2_consistent_with_graviton_1e-18": bool(abs(c2 - c_grav ** 2) < mp.mpf(10) ** -18)}


if __name__ == "__main__":
    d = build()
    with open(os.path.join(HERE, "results", "a3b_g0b_beta_photon_pole.json"), "w") as f:
        strict_json.dump(d, f, indent=2, sort_keys=True)
        f.write("\n")
    print(strict_json.dumps(d, indent=1))
