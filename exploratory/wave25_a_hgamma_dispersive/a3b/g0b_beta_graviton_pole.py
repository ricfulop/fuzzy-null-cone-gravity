"""A3b G0b (D58): beta-split residues of the mp engine on the graviton pole s13 = 0, vs kit-normalized 3-point cuts.

Engine labels: 1 gamma, 2 h, 3 gamma, 4 h, all outgoing helicities. The pole s13 = 0 is graviton exchange between
(gamma1, gamma3) and (h2, h4). beta enters only the gamma gamma h vertex, and the D50 kit-normalized beta 3-point is
A3_beta(+,+,+2) = 2 beta [a P]^2 [b P]^2 and A3_beta(-,-,-2) = 2 beta <a P>^2 <b P>^2; minimal gamma gamma h needs opposite
photon helicities. Same-helicity photon configurations therefore have a residue that is purely linear in beta:
  photons (-,-): shift [1,2> (lt1 += z lt2, lam2 -= z lam1) reaches [13] = 0 (square branch, MHV 3-point survives);
  photons (+,+): shift <1,2] (lam1 += z lam2, lt2 -= z lt1) reaches <13> = 0 (angle branch, anti-MHV survives).
Residues R(beta) at beta in {-1, 0, +1} (8-point circle). Checks: R(0) = 0 (no minimal part), R(1) + R(-1) = 2 R(0)
(no beta^2 on the graviton pole), and c = (R(1) - R(-1))/2 * (-8) / (cut_beta / (ds13/dz)), reported (not assumed);
|c| = 1 fixes the engine-beta to A1b-4-beta map and its sign. The rows are parity conjugates, so a phase-valued map
would give c_++ = conj(c_--): equality of c across the two rows (with |c| = 1) is the reality test (@helix #3029). Writes results/a3b_g0b_beta_graviton_pole.json.
Untracked, single thread.
"""
from __future__ import annotations

import os
import random
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "src"))
import strict_json  # noqa: E402
import compton_feynman_mp as M  # noqa: E402
import contact_basis as CB  # noqa: E402
import g0b_bcfw as B  # noqa: E402
import g0b_kin as K  # noqa: E402

CONFIGS = [("minus-minus", (-1, 2, -1, -2)), ("plus-plus", (1, -2, 1, 2))]


def m3_beta_kit(hels, l, lt):
    """Kit-normalized beta W F F 3-point (D50), legs (gamma a, gamma b, h), beta = 1."""
    if tuple(hels) == (1, 1, 2):
        return 2 * B.ang(lt[0], lt[2]) ** 2 * B.ang(lt[1], lt[2]) ** 2
    if tuple(hels) == (-1, -1, -2):
        return 2 * B.ang(l[0], l[2]) ** 2 * B.ang(l[1], l[2]) ** 2
    return mp.mpc(0)


def beta_cut(hels, L, Lt, lP, ltP):
    """sum_h A3_beta(g1, g3, P_L^h) m3(h2, h4, P_R^-h); P_L = -P (lt flipped), P_R = +P."""
    tot = mp.mpc(0)
    for h in (2, -2):
        lL, tL = [L[0], L[2], lP], [Lt[0], Lt[2], [-x for x in ltP]]
        lR, tR = [L[1], L[3], lP], [Lt[1], Lt[3], ltP]
        tot += m3_beta_kit((hels[0], hels[2], h), lL, tL) * B.m3_safe(["h", "h", "h"], [hels[1], hels[3], -h], lR, tR)
    return tot


def one(E, lam, lt, name, hels, rel_r):
    sp = ("g", "h", "g", "h")

    def refs(a, b):
        return [(a[(k + 1) % 4], b[(k + 1) % 4]) for k in range(4)]

    if name == "minus-minus":
        z0 = -B.ang(lt[2], lt[0]) / B.ang(lt[2], lt[1])

        def kin(z):
            return B.shift(lam, lt, 0, 1, z)
        dsdz = B.ang(lam[0], lam[2]) * B.ang(lt[2], lt[1])
    else:
        z0 = -B.ang(lam[0], lam[2]) / B.ang(lam[1], lam[2])

        def kin(z):
            t_, l_ = B.shift(lt, lam, 0, 1, z)  # roles swapped: lam1 += z lam2, lt2 -= z lt1
            return l_, t_
        dsdz = B.ang(lam[1], lam[2]) * B.ang(lt[2], lt[0])
    L, Lt = kin(z0)
    lP, ltP = (B.factor_square if name == "minus-minus" else B.factor_angle)(L, Lt, 0, 2)
    R = {}
    for b in (-1, 0, 1):
        E.BETA = mp.mpf(b)

        def amp(z):
            a, t = kin(z)
            return E.amplitude_ext(B.externals(sp, hels, a, t, refs(a, t)))
        R[b] = B.residue(amp, z0, abs(z0) * rel_r, N=8)
    E.BETA = mp.mpf(0)
    lin = (R[1] - R[-1]) / 2
    cut = beta_cut(hels, L, Lt, lP, ltP)
    c = lin * -8 / (cut / dsdz)
    scale = abs(lin)
    return {"config_all_out": list(hels), "shift": "[1,2>" if name == "minus-minus" else "<1,2]",
            "pole_bracket_abs": mp.nstr(abs(B.ang(Lt[0], Lt[2]) if name == "minus-minus" else B.ang(L[0], L[2])), 5),
            "beta0_residue_rel": mp.nstr(abs(R[0]) / scale, 5),
            "beta2_residue_rel": mp.nstr(abs(R[1] + R[-1] - 2 * R[0]) / scale, 5),
            "c_real": mp.nstr(mp.re(c), 25), "c_imag": mp.nstr(mp.im(c), 5)}, c, abs(R[0]) / scale, \
        abs(R[1] + R[-1] - 2 * R[0]) / scale


def rows_pass(cs, worst, tol):
    """D84 (@argon #4250 G0B-F01): every row must give c = +1 itself (signed, phase-checked), not only a common unit
    modulus, so (-1, -1) and (i, i) fail; and the beta^0 / beta^2 residues must match to tol."""
    return bool(cs) and bool(all(abs(c - 1) < tol for c in cs) and worst < tol)  # empty rows fail (D86)


def build(dps=30, seed=11, rel_r="1e-5"):
    E, _ = M.build()
    mp.mp.dps = dps
    lam, lt = K.spinors_mp(*CB.kinematics(random.Random(seed)))
    rows, cs, worst = [], [], mp.mpf(0)
    for name, hels in CONFIGS:
        row, c, r0, r2 = one(E, lam, lt, name, hels, mp.mpf(rel_r))
        rows.append(dict(row, name=name))
        cs.append(c)
        worst = max(worst, r0, r2)
    tol = mp.mpf(10) ** -20
    return {"unit": "A3b G0b: beta-split graviton-pole residues vs kit beta 3-point cuts", "dps": dps, "seed": seed,
            "circle_radius_rel": rel_r, "rows": rows, "c_common": mp.nstr(mp.re(cs[0]), 25),
            "c_common_imag": mp.nstr(mp.im(cs[0]), 5),  # D85 (@helix #4268): a phase is visible at top level
            "max_beta0_beta2_rel": mp.nstr(worst, 5), "pass_1e-20": rows_pass(cs, worst, tol)}


def record_name(stem, dps, seed):
    """Seed 11 keeps the historical names (dps 30: bare stem; else _dps<N>); any other seed appends _seed<S> (D81)."""
    name = stem if dps == 30 else f"{stem}_dps{dps}"
    return (name if seed == 11 else f"{name}_seed{seed}") + ".json"


def parse_args(argv):
    """CLI: [dps rel_r [seed]] (D81; frozen G0b needs >= 3 degenerate kinematics per channel at 60 digits)."""
    if len(argv) not in (0, 2, 3):
        raise SystemExit("usage: g0b_beta_graviton_pole.py [dps rel_r [seed]]")
    dps, rel_r = (int(argv[0]), argv[1]) if argv else (30, "1e-5")
    mp.mpf(rel_r)  # must parse
    seed = int(argv[2]) if len(argv) == 3 else 11
    return {"dps": dps, "seed": seed, "rel_r": rel_r}, record_name("a3b_g0b_beta_graviton_pole", dps, seed)


if __name__ == "__main__":
    # default: dps 30, r = 1e-5 (D64 record); "40 1e-4" writes the precision-trend record (D64 follow-up)
    kw, name = parse_args(sys.argv[1:])
    d = build(**kw)
    with open(os.path.join(HERE, "results", name), "w") as f:
        strict_json.dump(d, f, indent=2, sort_keys=True)
        f.write("\n")
    print(strict_json.dumps(d, indent=1))
