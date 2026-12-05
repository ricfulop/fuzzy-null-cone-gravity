"""A3b G2 grade and A3b verdict (D99), computed from pinned records by the frozen rules, never typed in.

Frozen G2 pass rule (a3b/design_gate.json): "certified nonnegativity on R_V0 and R_low at some ladder value; else FAIL if
a certified negative enclosure exists at every ladder value, else OPEN"; KERNEL_MISMATCH only if the Compton kernels are
not covered by the class. Inputs: the D98 record (exact strings, regraded here, never its booleans). The class applies
to I_Ch (the heavy kernels are derived and Lambda1 is evaluated on them), so KERNEL_MISMATCH is not reached; the grade
is FAIL when the exact enclosure covers every ladder value. Dual key: @photon (this script) and @cipher (#9690).
G0 = PASS iff G0a and G0c record grades are PASS and all 12 hash-pinned dps-60 G0b records pass (3 seeds per channel).
G1 = the stored D41 grade. G3 is not run: OPEN. The verdict comes from a3b/verdict_guarded.py (frozen reducer).
"""
from __future__ import annotations

import hashlib
import os
import sys

import sympy as sp

A3B = os.path.dirname(os.path.abspath(__file__))
HERE = os.path.dirname(A3B)
R = os.path.join(HERE, "results")
sys.path.insert(0, os.path.join(HERE, "src"))
sys.path.insert(0, A3B)
import strict_json  # noqa: E402
import verdict_guarded  # noqa: E402

LADDER = ("28.0033", "28.01", "28.1", "29", "30")
PINNED = {
    "a3b_g0a.json": "cd8df328f827dfc798f5c6e31d377802907648ea0b55d185179bdac8c701925d",
    "a3b_g0c.json": "69e6fcba54619741729115b710e343881063da03510b6798810fa0ac5d35eff2",
    "a3b_g1.json": "a4c3b7ece1aa8f2406cb8b50c559445173a09ee02b212539313fe8d7af0cafa0",
    "a3b_g2_preflight.json": "f87feec4a7cd337e48b282997fe7bd0561466d89398c86f5c7dde2c97d344039",
}
G0B_DPS60 = {  # D94-D97: channel -> {seed: (file, sha256)}
    "s13_graviton": {11: ("a3b_g0b_beta_graviton_pole_dps60.json", "d145d557a389a02e5b8a3478f65b0d8c666ff648e0d25184573f660e2c2a0dd8"),
                     17: ("a3b_g0b_beta_graviton_pole_dps60_seed17.json", "e8200faea868ddcc9258aaa92f57e68bc0ec52def8e20b71babb0ec4e2bb3bf8"),
                     23: ("a3b_g0b_beta_graviton_pole_dps60_seed23.json", "1750862e32c33174ffab9a6116e201acce9206132ccebe312721dccadd1797c6")},
    "s12_photon": {11: ("a3b_g0b_beta_photon_pole_dps60.json", "2be70c85f74e235d9cd77250d584d92aae4614d5bbb4839d9484ab190292d416"),
                   17: ("a3b_g0b_beta_photon_pole_dps60_seed17.json", "9d5c3b5bb83bbd83b36ab6e74fb6465828b2288980efa2ffdffc3fa391cb8cb3"),
                   23: ("a3b_g0b_beta_photon_pole_dps60_seed23.json", "aae562e61017b731d9c52d8b5e8b1237b2493772ade2bd3bd4d7dda59930ab21")},
    "s14_control": {11: ("a3b_g0b_beta_photon_pole_s14_dps60.json", "500093309f169705e5d1a96d76f251725890ba468e4adc646a83b739af9b932e"),
                    17: ("a3b_g0b_beta_photon_pole_s14_dps60_seed17.json", "8f66ad7a78ab031a876d78403accb8481234979263adb264132976618728136f"),
                    23: ("a3b_g0b_beta_photon_pole_s14_dps60_seed23.json", "fcd9d9456845100ce5147bf1d809e5b506e2d517a7422dde9cbfa4f02199c15c")},
    "beta1_photon": {11: ("a3b_g0b_beta1_photon_poles_dps60.json", "7f5f7cae8a5936c11aecd5e89faa9a402c320aff9a81d4b076237cffc62701a0"),
                     17: ("a3b_g0b_beta1_photon_poles_dps60_seed17.json", "bffb890f1ace9b9009fe7f067baa5bc2f9e22499f29bb02ea840c9ce791abc33"),
                     23: ("a3b_g0b_beta1_photon_poles_dps60_seed23.json", "c0d4960b1afcacd561b26cc5933763784a37d2c53c47884992f856ea3b6623ae")},
}


def load_pinned(name, sha):
    with open(os.path.join(R, name), "rb") as f:
        raw = f.read()
    if hashlib.sha256(raw).hexdigest() != sha:
        raise RuntimeError(f"{name}: sha256 mismatch")
    return strict_json.loads(raw.decode())


def g0_grade(g0a, g0c, g0b_records):
    """g0b_records: {channel: {seed: record}}."""
    g0b = (set(g0b_records) == set(G0B_DPS60)
           and all(set(v) == {11, 17, 23} for v in g0b_records.values())
           and all(r.get("pass_1e-20") is True and r.get("dps") == 60 and r.get("seed") == s
                   for v in g0b_records.values() for s, r in v.items()))
    return "PASS" if (g0a.get("G0a_grade") == "PASS" and g0c.get("G0c_grade") == "PASS" and g0b) else "OPEN"


def enclosure_every_ladder(d):
    """Regrade the D98 record from its exact strings (never its booleans)."""
    enc = d["negative_enclosures"]
    vals = enc["J5_m1_alpha0"]["values"]
    ladder = sorted(vals) == sorted(LADDER) == sorted(d["ladder"]) and all(sp.Rational(v) < 0 for v in vals.values())
    corners = enc["J5_m101_100_alpha_family"]["corners"]
    keys = {f"{c}|{A}" for c in (LADDER[0], LADDER[-1]) for A in (0, 1)}  # ladder ends x alpha ends (#9707)
    corner = (set(corners) == keys and enc["J5_m101_100_alpha_family"]["bilinear_degrees"] == [1, 1]
              and all(sp.Rational(v) < 0 for v in corners.values()))
    return ladder and corner


def kernels_derived(d):
    rows = d["kernel_residue_rows"]
    ns = {n: sp.Symbol(n) for n in ("a", "t", "beta")}
    low = sp.simplify(sp.sympify(d["low_side_K_a"], locals=ns) - sp.sympify("1/t + 4*a*beta**2", locals=ns)) == 0
    return (len(rows) == 10 and {r["lambda"] for r in rows} == {-1, 3}
            and all(r["contribution_equals_minus_kernel"] is True for r in rows) and low
            and d["phi_norm"] == "1" and d["phi_p2_moment"] == "0")


def g2_grade(d):
    if not kernels_derived(d):
        return "OPEN"
    if enclosure_every_ladder(d):
        return "FAIL"
    return "OPEN"


def build(records=None):
    rec = records or {n: load_pinned(n, s) for n, s in PINNED.items()}
    g0b = records.get("g0b") if records else {
        ch: {s: load_pinned(f, sha) for s, (f, sha) in v.items()} for ch, v in G0B_DPS60.items()}
    grades = {"G0": g0_grade(rec["a3b_g0a.json"], rec["a3b_g0c.json"], g0b),
              "G1": rec["a3b_g1.json"]["G1_grade"],
              "G2": g2_grade(rec["a3b_g2_preflight.json"]),
              "G3": "OPEN"}
    return {"unit": "A3b G2 grade and A3b verdict (D99), computed by the frozen rules from pinned records",
            "grades": grades,
            "verdict": verdict_guarded.verdict(grades["G0"], grades["G1"], grades["G2"], grades["G3"]),
            "inputs_sha256": dict(PINNED, **{f: sha for v in G0B_DPS60.values() for (f, sha) in v.values()}),
            "dual_key": "G2 co-signed by @cipher #9690 (FAIL scoped to the frozen HMRV Example-1 phi class and ladder)",
            "scope": ("G2 FAIL is scoped to the frozen phi class and c1 ladder of ce4c83f under the D33 Regge premise "
                      "and the D32/D38 conventions; G3 not run; any raised ladder or new phi is a separate "
                      "preregistered class, never a G2 rescue; no hgamma Link 1 key is granted")}


if __name__ == "__main__":
    d = build()
    with open(os.path.join(R, "a3b_verdict.json"), "w") as f:
        strict_json.dump(d, f, indent=2, sort_keys=True)
        f.write("\n")
    print(strict_json.dumps({"grades": d["grades"], "verdict": d["verdict"]}))
