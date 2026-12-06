"""A3b G0b (D92, prepared): beta-linear residue of the mp engine on the photon poles s12 = 0 and s14 = 0 of the two
graviton-pole configurations, vs kit 3-point cuts. These are the open rows of the D89 inventory.

Rows (engine labels 1 gamma, 2 h, 3 gamma, 4 h, all outgoing), each on its live branch, using the D89 branch shifts:
  minus (-1,+2,-1,-2): s12 on <12> = 0 via [3,1>, s14 on [14] = 0 via [1,3>
  plus  (+1,-2,+1,+2): s12 on [12] = 0 via [1,3>, s14 on <14> = 0 via [3,1>
Only legs 1 and 3 are shifted, so the partner-leg polarization refs k -> k + 2 give z-independent denominators [13],
[24], <13>, <24> on every row (@argon #4589/#4638, @swift-pumice #4622/#4706, @helix #4614). For the audited closed
form, each contour has zero N = 8 alias (@pumice #4619, @swift-pumice #4706).
Grade per row: c = (R(1) - R(-1))/2 x (-8) / (beta-linear cut / ds/dz), which must equal +1 itself (signed, D84
rows_pass). R(0) and the beta^2 part must vanish relative to the beta-linear residue. D91 fixed the prediction c = +1
before any run: the beta-linear cuts of s12, s13 and s14 are residues of one rational function, and the engine s13 rows
give c = +1.
CLI [dps [rel_r [seed]]]; dps 30 writes a3b_g0b_beta1_photon_poles.json, other dps _dps<dps>, seed != 11 _seed<seed>.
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
import g0b_pole_inventory as I  # noqa: E402
from g0b_beta_graviton_pole import rows_pass  # noqa: E402

ROWS = [("minus", (-1, 2, -1, -2), "s12", "angle"), ("minus", (-1, 2, -1, -2), "s14", "square"),
        ("plus", (1, -2, 1, 2), "s12", "square"), ("plus", (1, -2, 1, 2), "s14", "angle")]


def refs(lam, lt):
    """Partner-leg polarization refs: leg k -> leg k + 2 (z-independent under any {1, 3} shift)."""
    return [(lam[(k + 2) % 4], lt[(k + 2) % 4]) for k in range(4)]


def ref_denominators(hels, lam, lt, ref_list):
    """|denominator| of each external polarization: [k r] for negative helicity, <r k> for positive."""
    return [abs(B.ang(lt[k], ref_list[k][1])) if hels[k] < 0 else abs(B.ang(ref_list[k][0], lam[k])) for k in range(4)]


def pole(lam, lt, channel, branch):
    """(z0, kin, ds/dz) for the D89 branch shift: square branch [ab] = 0 via lt_a += z lt_c, lam_c -= z lam_a; angle
    branch <ab> = 0 via lam_a -= z lam_c, lt_c += z lt_a, with s_ab = <ab>[ba]."""
    (a, b), (c, _) = I.CHANNELS[channel]
    if branch == "square":
        z0 = -B.ang(lt[a], lt[b]) / B.ang(lt[c], lt[b])
        i, j, dsdz = a, c, B.ang(lam[a], lam[b]) * B.ang(lt[b], lt[c])
    else:
        z0 = B.ang(lam[a], lam[b]) / B.ang(lam[c], lam[b])
        i, j, dsdz = c, a, -B.ang(lam[c], lam[b]) * B.ang(lt[b], lt[a])

    def kin(z):
        return B.shift(lam, lt, i, j, z)
    return z0, kin, dsdz


def one(E, lam, lt, name, hels, channel, branch, rel_r):
    sp = I.SPECIES
    z0, kin, dsdz = pole(lam, lt, channel, branch)
    L, Lt, (lP, ltP) = I.branch_kinematics(lam, lt, channel, branch)
    _, cut1, _ = I.cut_orders(hels, channel, L, Lt, lP, ltP)
    R = {}
    for b in (-1, 0, 1):
        E.BETA = mp.mpf(b)

        def amp(z):
            a, t = kin(z)
            return E.amplitude_ext(B.externals(sp, hels, a, t, refs(a, t)))
        R[b] = B.residue(amp, z0, abs(z0) * rel_r, N=8)
    E.BETA = mp.mpf(0)
    lin = (R[1] - R[-1]) / 2
    c = lin * -8 / (cut1 / dsdz)
    b0, b2 = abs(R[0]) / abs(lin), abs(R[1] + R[-1] - 2 * R[0]) / abs(lin)
    row = {"name": name, "config_all_out": list(hels), "channel": channel, "branch": branch,
           "shift": "[3,1>" if (branch == "angle") else "[1,3>",
           "ref_denominator_min_abs": mp.nstr(min(ref_denominators(hels, L, Lt, refs(L, Lt))), 5),
           "beta0_residue_rel": mp.nstr(b0, 5), "beta2_residue_rel": mp.nstr(b2, 5),
           "c_real": mp.nstr(mp.re(c), 25), "c_imag": mp.nstr(mp.im(c), 5)}
    return row, c, max(b0, b2)


def build(dps=30, seed=11, rel_r="1e-5"):
    mp.mp.dps = dps
    E, _ = M.build()
    mp.mp.dps = dps
    lam, lt = K.spinors_mp(*CB.kinematics(random.Random(seed)))
    rows, cs, worst = [], [], mp.mpf(0)
    for name, hels, ch, br in ROWS:
        row, c, w = one(E, lam, lt, name, hels, ch, br, mp.mpf(rel_r))
        rows.append(row)
        cs.append(c)
        worst = max(worst, w)
    tol = mp.mpf(10) ** -20
    return {"unit": "A3b G0b: beta-linear photon-pole residues (s12, s14) of the graviton-pole configurations vs kit "
                    "cuts", "dps": dps, "seed": seed, "circle_radius_rel": rel_r, "rows": rows,
            "polarization_refs": "leg k -> leg k + 2 (z-independent denominators)",
            "prediction": "c = +1 on every row (D91, fixed before the run)",
            "max_beta0_beta2_rel": mp.nstr(worst, 5), "pass_1e-20": rows_pass(cs, worst, tol)}


def parse_args(argv):
    if len(argv) > 3:
        raise SystemExit("usage: g0b_beta1_photon_poles.py [dps [rel_r [seed]]]")
    dps = int(argv[0]) if argv else 30
    rel_r = argv[1] if len(argv) > 1 else "1e-5"
    mp.mpf(rel_r)  # must parse
    seed = int(argv[2]) if len(argv) > 2 else 11
    stem = "a3b_g0b_beta1_photon_poles" if dps == 30 else f"a3b_g0b_beta1_photon_poles_dps{dps}"
    return {"dps": dps, "seed": seed, "rel_r": rel_r}, (stem if seed == 11 else f"{stem}_seed{seed}") + ".json"


if __name__ == "__main__":
    kw, out = parse_args(sys.argv[1:])
    d = build(**kw)
    with open(os.path.join(HERE, "results", out), "w") as f:
        strict_json.dump(d, f, indent=2, sort_keys=True)
        f.write("\n")
    print(strict_json.dumps(d, indent=1))
