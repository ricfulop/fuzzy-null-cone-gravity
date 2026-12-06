"""A3b G0b (D88, prepared): beta-split residue of the mp engine on the second photon pole s14 = 0, vs kit 3-point cuts.

Engine labels 1 gamma, 2 h, 3 gamma, 4 h, all outgoing; elastic configuration (-1, -2, +1, +2), as in the s12 check
(g0b_beta_photon_pole.py). The pole s14 = 0 is photon exchange between (gamma1, h4) and (gamma3, h2).
Branch selection (@photon #4480): a minimal gamma gamma h 3-point has helicity sum -2 (angle type, lives where the
square brackets vanish) or +2 (square type, lives where the angle brackets vanish); the beta R F F 3-point needs all
three helicities equal (D50). On [14] = 0 the left vertex (g1-, h4+, P^h) would need h = -3, so the [1,3> shift used for
s12 reaches a branch with identically zero residue. The pole lives on <14> = 0, reached by the [3,1> shift
(lt3 += z lt1, lam1 -= z lam3): <14>(z) = <14> - z <34>, s14(z) = <14>(z) [41].
  left  (g1-, h4+, -P^h): square type needs h = +1
  right (g3+, h2-, +P^-h): angle type, h = +1 -> -P^- on the right
  no vertex has three equal helicities, so the beta cut is identically 0 (beta-linear and beta^2 both).
Checks: R(0) * (-8) = minimal cut / (ds14/dz) with ratio +1; R(1) - R(0) and R(-1) - R(0) both vanish relative to R(0),
i.e. the beta contact terms carry no s14 pole. No graviton record is needed: this pole measures no beta coupling.
CLI [dps [rel_r [seed]]]; dps 30 writes a3b_g0b_beta_photon_pole_s14.json, other dps _dps<dps>, seed != 11 _seed<seed>.
Untracked, single thread; run only under the #668 load guard.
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


def pole(lam, lt):
    """[3,1> shift: z0 with <14>(z0) = 0, the shifted kinematics map, and ds14/dz = -<34>[41]."""
    z0 = B.ang(lam[0], lam[3]) / B.ang(lam[2], lam[3])

    def kin(z):
        return B.shift(lam, lt, 2, 0, z)
    dsdz = -B.ang(lam[2], lam[3]) * B.ang(lt[3], lt[0])
    return z0, kin, dsdz


def competing_pole_rho(lam, z0):
    """Relative distance |z12 - z0| / |z0| of the only other shifted Mandelstam pole: <12>(z) = <12> - z <32>
    (s13 and s14's square bracket are unshifted)."""
    z12 = B.ang(lam[0], lam[1]) / B.ang(lam[2], lam[1])
    return abs(z12 - z0) / abs(z0)


def refs(lam, lt):
    """Polarization reference of leg k is leg k + 2 (@argon #4589, @helix #4614). Under [3,1> the brackets that enter
    the polarization denominators, [13], [24], <13>, <24>, are z-independent and nonzero at z0. The s12-style
    choice k + 1 divides by [2 3^](z)^2 and <1^ 4>(z)^2, which both vanish at z0. The pole is gauge-invariant, but
    that choice loses about 17 digits at dps 30 with rel_r = 1e-5 (measured by @helix)."""
    return [(lam[(k + 2) % 4], lt[(k + 2) % 4]) for k in range(4)]


def ref_denominators(lam, lt, ref_list):
    """|denominator| of each external polarization: [k r] for negative helicity, <r k> for positive."""
    return [abs(B.ang(lt[k], ref_list[k][1])) if HELS[k] < 0 else abs(B.ang(ref_list[k][0], lam[k])) for k in range(4)]


def cuts(L, Lt, lP, ltP):
    """Minimal, beta-linear and beta^2 (beta = 1) cuts on <14> = 0: sum over internal photon helicity h of
    left(1, 4, -P^h) x right(3, 2, +P^-h). -P uses the kit continuation |-p> = i|p>, |-p] = i|p] (D77)."""
    lm_, mt = [1j * x for x in lP], [1j * x for x in ltP]
    cmin, cbeta1, cbeta2 = mp.mpc(0), mp.mpc(0), mp.mpc(0)
    for h in (1, -1):
        lm = B.m3_safe(["g", "h", "g"], [HELS[0], HELS[3], h], [L[0], L[3], lm_], [Lt[0], Lt[3], mt])
        rm = B.m3_safe(["g", "h", "g"], [HELS[2], HELS[1], -h], [L[2], L[1], lP], [Lt[2], Lt[1], ltP])
        cmin += lm * rm
        lb = m3_beta_kit((HELS[0], h, HELS[3]), [L[0], lm_, L[3]], [Lt[0], mt, Lt[3]])
        rb = m3_beta_kit((HELS[2], -h, HELS[1]), [L[2], lP, L[1]], [Lt[2], ltP, Lt[1]])
        cbeta1 += lm * rb + lb * rm
        cbeta2 += lb * rb
    return cmin, cbeta1, cbeta2


def grade(r0, dplus, dminus, cbeta1, cbeta2, tol=None):
    """Pass: beta^0 ratio +1 (signed) and both beta shifts of the residue in [0, tol) relative to R(0), with zero
    beta-linear and beta^2 cuts; a NaN anywhere fails (comparisons with NaN are False). tol is built at call time, so
    it carries the caller's precision (@argon #4589)."""
    tol = mp.mpf(10) ** -20 if tol is None else tol
    return {"pass_1e-20": bool(abs(r0 - 1) < tol and 0 <= dplus < tol and 0 <= dminus < tol and cbeta1 == 0
                               and cbeta2 == 0)}


def build(dps=30, seed=11, rel_r="1e-5"):
    mp.mp.dps = dps
    E, _ = M.build()
    mp.mp.dps = dps
    lam, lt = K.spinors_mp(*CB.kinematics(random.Random(seed)))
    sp = ("g", "h", "g", "h")
    z0, kin, dsdz = pole(lam, lt)
    L, Lt = kin(z0)
    lP, ltP = B.factor_angle(L, Lt, 0, 3)
    R = {}
    for b in (-1, 0, 1):
        E.BETA = mp.mpf(b)

        def amp(z):
            a, t = kin(z)
            return E.amplitude_ext(B.externals(sp, HELS, a, t, refs(a, t)))
        R[b] = B.residue(amp, z0, abs(z0) * mp.mpf(rel_r), N=8)
    E.BETA = mp.mpf(0)
    cmin, cbeta1, cbeta2 = cuts(L, Lt, lP, ltP)
    r0 = R[0] * -8 / (cmin / dsdz)
    dplus, dminus = abs(R[1] - R[0]) / abs(R[0]), abs(R[-1] - R[0]) / abs(R[0])
    return {"unit": "A3b G0b: beta-split second photon-pole residue (elastic, s14) vs kit cuts", "dps": dps,
            "seed": seed, "config_all_out": list(HELS), "shift": "[3,1>", "pole": "s14 = 0 (<14> = 0)",
            "circle_radius_rel": rel_r, "competing_pole_rho": mp.nstr(competing_pole_rho(lam, z0), 5),
            "pole_bracket_abs": mp.nstr(abs(B.ang(L[0], L[3])), 5),
            "beta0_ratio_real": mp.nstr(mp.re(r0), 25), "beta0_ratio_imag": mp.nstr(mp.im(r0), 5),
            "beta0_ratio_minus_1_abs": mp.nstr(abs(r0 - 1), 5),
            "beta_plus1_shift_rel": mp.nstr(dplus, 5), "beta_minus1_shift_rel": mp.nstr(dminus, 5),
            "beta_linear_cut_abs": mp.nstr(abs(cbeta1), 5), "beta2_cut_abs": mp.nstr(abs(cbeta2), 5),
            "polarization_refs": "leg k -> leg k + 2 (z-independent denominators)",
            "ref_denominator_min_abs": mp.nstr(min(ref_denominators(L, Lt, refs(L, Lt))), 5),
            "scope": "s14 photon pole of the elastic configuration: minimal factorization with ratio +1 and no beta "
                     "residue (no equal-helicity vertex on either side); measures no beta coupling",
            **grade(r0, dplus, dminus, cbeta1, cbeta2)}


def parse_args(argv):
    if len(argv) > 3:
        raise SystemExit("usage: g0b_beta_photon_pole_s14.py [dps [rel_r [seed]]]")
    dps = int(argv[0]) if argv else 30
    rel_r = argv[1] if len(argv) > 1 else "1e-5"
    mp.mpf(rel_r)  # must parse
    seed = int(argv[2]) if len(argv) > 2 else 11
    stem = "a3b_g0b_beta_photon_pole_s14" if dps == 30 else f"a3b_g0b_beta_photon_pole_s14_dps{dps}"
    return {"dps": dps, "seed": seed, "rel_r": rel_r}, (stem if seed == 11 else f"{stem}_seed{seed}") + ".json"


if __name__ == "__main__":
    kw, out = parse_args(sys.argv[1:])
    d = build(**kw)
    with open(os.path.join(HERE, "results", out), "w") as f:
        strict_json.dump(d, f, indent=2, sort_keys=True)
        f.write("\n")
    print(strict_json.dumps(d, indent=1))
