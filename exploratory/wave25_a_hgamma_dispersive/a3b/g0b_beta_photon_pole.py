"""A3b G0b (D64, prepared): beta-split residue of the mp engine on the photon pole s12 = 0, vs kit 3-point cuts.

Engine labels 1 gamma, 2 h, 3 gamma, 4 h, all outgoing; elastic configuration (-1, -2, +1, +2). The pole s12 = 0 is
photon exchange between (gamma1, h2) and (gamma3, h4). Shift [1,3> (lt1 += z lt3, lam3 -= z lam1) gives
s12(z) = <12>([21] + z [23]) and reaches [12] = 0 (square branch on the left, angle branch on the right).
Helicity selection, internal photon P (left outgoing -P, right outgoing +P):
  left minimal (g1-, h2-, P+) x right minimal (g3+, h4+, -P-)  -> beta^0
  left beta    (g1-, P-, h2-) x right beta    (g3+, -P+, h4+)  -> beta^2
  mixed terms need a minimal gamma gamma h vertex with equal photon helicities -> 0, so no beta-linear part.
Checks: (R(1) - R(-1))/2 = 0; R(0) * (-8) = minimal cut / (ds12/dz); (R(1) + R(-1) - 2 R(0))/2 * (-8) = c2 * beta-cut
/ (ds12/dz) with c2 compared with c_mm c_pp from a pinned graviton record (left vertex all-minus, right all-plus), not
with a hard-coded +1. For beta_e R F F + beta_o R F F~, c_pp = beta_e + i beta_o and c_mm = beta_e - i beta_o, so this
pole measures beta_e^2 + beta_o^2 only; the sign and parity (beta_o = 0) come from the graviton rows (@helix #3005,
#3029, #3083, #3095; @quartz #3079, #3088; @basalt #3075). The beta 3-point in kit normalization is the
D50 form. CLI [dps [rel_r [grav_record]]] (D70); the graviton record is bound by an independent sha256 pin. Untracked, single thread; run only under the #668 load guard.
"""
from __future__ import annotations

import hashlib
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
    right(3, 4, +P^-h); minimal uses kit m3 for (g, h, g); beta uses m3_beta_kit on (gamma, gamma, h) ordering.
    The -P leg uses the kit's own continuation |-p> = i|p>, |-p] = i|p] (treekit.py header), under which the kit's
    factorization rule holds with phi = 1 for bosons (D77). The (lam, -lt) continuation used before differs by the
    little-group factor i^(-2h): +1 for an internal graviton, -1 for an internal photon."""
    lm_, mt = [1j * x for x in lP], [1j * x for x in ltP]
    cmin, cbeta = mp.mpc(0), mp.mpc(0)
    for h in (1, -1):
        lm = B.m3_safe(["g", "h", "g"], [HELS[0], HELS[1], h], [L[0], L[1], lm_], [Lt[0], Lt[1], mt])
        rm = B.m3_safe(["g", "h", "g"], [HELS[2], HELS[3], -h], [L[2], L[3], lP], [Lt[2], Lt[3], ltP])
        cmin += lm * rm
        lb = m3_beta_kit((HELS[0], h, HELS[1]), [L[0], lm_, L[1]], [Lt[0], mt, Lt[1]])
        rb = m3_beta_kit((HELS[2], -h, HELS[3]), [L[2], lP, L[3]], [Lt[2], ltP, Lt[3]])
        cbeta += lb * rb
    return cmin, cbeta


def grade(r0, lin, quad, c2, c_mm, c_pp, tol=mp.mpf(10) ** -20, tol_c=mp.mpf(10) ** -18):
    """Photon-pole pass flags: beta^0 match, no beta-linear part, Im c2 = 0 and |c2| = 1 (modulus guard, sign-neutral);
    c2 = c_mm c_pp graded at the graviton record's precision; rows equal (parity) and rows conjugate (reality) are
    separate flags, and all four together support only "c = +-1, parity-even". All four are sign-blind: (c_mm, c_pp, c2) =
    (-1, -1, +1) passes too, so the sign c = +1 comes only from the signed, pinned graviton rows (@pumice #3357)."""
    return {"pass_1e-20": bool(abs(r0 - 1) < tol and abs(lin) < tol * abs(quad) and abs(mp.im(c2)) < tol
                               and abs(abs(c2) - 1) < tol),
            "c2_consistent_with_graviton_1e-18": bool(abs(c2 - c_mm * c_pp) < tol_c),
            # orthogonal parity statement, from the graviton rows only (@helix #3112, @quartz #3131)
            "graviton_rows_equal_1e-18": bool(abs(c_mm - c_pp) < tol_c),
            # reality: conjugate rows (c_pp = conj c_mm), so a common phase (i, i) or (-i, -i) fails; with rows equal
            # this makes c_mm = c_pp real and c2 = |c|^2 a norm (@pumice #3251, @helix #3259)
            "graviton_rows_conjugate_1e-18": bool(abs(c_pp - mp.conj(c_mm)) < tol_c)}


# independently supplied sha256 of each graviton record the photon pole may bind to (@pumice #3151); a record that is
# not listed here, or whose bytes do not match, is refused
PINNED_GRAVITON_SHA256 = {
    "a3b_g0b_beta_graviton_pole.json": "5da3c522ec9a61ea720b454cf1af761c8ffc21f328aa6b3f1986364ae62937b9",
    "a3b_g0b_beta_graviton_pole_dps40.json": "35216a4d3a1e431b9c5a9fc53cf04a1f855d38b43e17f75a03db56ca690d681a",  # D73: dps 40, r = 1e-4
}
GRAVITON_ROWS = {"minus-minus": [-1, 2, -1, -2], "plus-plus": [1, -2, 1, 2]}


def graviton_reference(grav_record, expected_sha256=None):
    """Pinned graviton-pole reference (@helix #3071, @pumice #3151): (sha256, dps, c_mm, c_pp). The record bytes must
    match an expected sha256 supplied apart from the record (default: PINNED_GRAVITON_SHA256), and the record must hold
    exactly one row of each helicity with its configuration, so a duplicate or relabelled row cannot pass silently."""
    with open(os.path.join(HERE, "results", grav_record), "rb") as f:
        graw = f.read()
    sha = hashlib.sha256(graw).hexdigest()
    expected = expected_sha256 if expected_sha256 is not None else PINNED_GRAVITON_SHA256.get(grav_record)
    if expected is None or sha != expected:
        raise ValueError(f"graviton record {grav_record} sha256 {sha} does not match the expected pin {expected}")
    grav = strict_json.loads(graw.decode("utf-8"))
    rows = grav["rows"]
    names = [r["name"] for r in rows]
    if sorted(names) != sorted(GRAVITON_ROWS):
        raise ValueError(f"graviton record needs exactly one row of each helicity, got {names}")
    cs = {}
    for r in rows:
        if r["config_all_out"] != GRAVITON_ROWS[r["name"]]:
            raise ValueError(f"graviton row {r['name']} has configuration {r['config_all_out']}")
        cs[r["name"]] = mp.mpc(mp.mpf(r["c_real"]), mp.mpf(r["c_imag"]))
    return sha, grav["dps"], cs["minus-minus"], cs["plus-plus"]


def build(dps=30, seed=11, rel_r="1e-5", grav_record="a3b_g0b_beta_graviton_pole.json"):
    mp.mp.dps = dps
    # bind the graviton record before any engine work, so a tampered or unpinned record fails fast (@pumice #3357)
    gsha, gdps, c_mm, c_pp = graviton_reference(grav_record)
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
    # the elastic photon pole joins the all-minus beta vertex (left) to the all-plus one (right), so it measures
    # c_mm * c_pp = beta_e^2 + beta_o^2 (@quartz #3079, @helix #3083/#3095), not either row squared
    dev_prod = abs(c2 - c_mm * c_pp)
    return {"unit": "A3b G0b: beta-split photon-pole residue (elastic) vs kit cuts", "dps": dps, "seed": seed,
            "config_all_out": list(HELS), "shift": "[1,3>", "pole": "s12 = 0 ([12] = 0)",
            "circle_radius_rel": rel_r, "pole_bracket_abs": mp.nstr(abs(B.ang(Lt[0], Lt[1])), 5),
            "beta0_ratio_minus_1_abs": mp.nstr(abs(r0 - 1), 5),
            "beta_linear_rel": mp.nstr(abs(lin) / abs(quad), 5),
            "c2_real": mp.nstr(mp.re(c2), 25), "c2_imag": mp.nstr(mp.im(c2), 5),
            "graviton_record": grav_record, "graviton_record_sha256": gsha, "graviton_record_dps": gdps,
            "c2_minus_c_mm_c_pp_abs": mp.nstr(dev_prod, 5),
            "scope": "photon pole certifies only c2 = c_mm c_pp (blind to rotations on the unit circle); c2 is the norm "
                     "|c|^2 only when the rows are conjugate (graviton_rows_conjugate_1e-18); equal and conjugate "
                     "rows (both flags checked, not assumed) give c = +-1 and parity-evenness; the sign c = +1 comes only "
                     "from the signed, pinned graviton rows",
            # beta^0 match, no beta-linear part, Im c2 = 0 and |c2| = 1 (modulus guard, sign-neutral, @basalt #3075);
            # c2 = c_mm c_pp graded at 1e-18, the graviton record's own precision (D64: 2e-19)
            **grade(r0, lin, quad, c2, c_mm, c_pp)}


def parse_args(argv):
    """CLI (@swift-pumice #3162, @quartz #3171): [dps [rel_r [grav_record [seed]]]]; returns (build kwargs, output
    name). dps 30 writes a3b_g0b_beta_photon_pole.json, any other dps a3b_g0b_beta_photon_pole_dps<dps>.json; a seed
    other than 11 appends _seed<seed> (D81). The graviton rows c_mm, c_pp are kinematics-independent constants, so any
    pinned graviton record may serve any seed."""
    if len(argv) > 4:
        raise SystemExit("usage: g0b_beta_photon_pole.py [dps [rel_r [grav_record [seed]]]]")
    dps = int(argv[0]) if argv else 30
    rel_r = argv[1] if len(argv) > 1 else "1e-5"
    mp.mpf(rel_r)  # must parse
    grav = argv[2] if len(argv) > 2 else "a3b_g0b_beta_graviton_pole.json"
    if grav not in PINNED_GRAVITON_SHA256:
        raise SystemExit(f"graviton record {grav} has no pinned sha256")
    seed = int(argv[3]) if len(argv) > 3 else 11
    stem = "a3b_g0b_beta_photon_pole" if dps == 30 else f"a3b_g0b_beta_photon_pole_dps{dps}"
    out = (stem if seed == 11 else f"{stem}_seed{seed}") + ".json"
    return {"dps": dps, "seed": seed, "rel_r": rel_r, "grav_record": grav}, out


if __name__ == "__main__":
    kw, out = parse_args(sys.argv[1:])
    d = build(**kw)
    with open(os.path.join(HERE, "results", out), "w") as f:
        strict_json.dump(d, f, indent=2, sort_keys=True)
        f.write("\n")
    print(strict_json.dumps(d, indent=1))
