"""Regenerate every JSON of Audit X16B (strict RFC-8259, allow_nan=False).

    python3 reproduce.py

Writes x16b_geometry.json, x16b_control.json, x16b_running.json, x16b_proton.json and
x16b_comparison.json (three-way agreement table 16A / 16B / X16B). The 16A and 16B numbers are read
from their commits with `git show` (data only; no audited code is imported or executed), and the
sha256 of each blob is recorded.
"""
from __future__ import annotations

import hashlib
import json
import subprocess
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

import x16b_control as C
import x16b_geometry as G
import x16b_proton as P
import x16b_running as R

HERE = Path(__file__).resolve().parent
SRC_16A = ("6bf5e882588dc598abbdc3d175e04da76bd70194",
           "exploratory/wave16_track16a_ftheory_p39_spectrum/p39_geometry_handoff.json")
SRC_16B_GEO = ("8b739c2ef7e5b89cfa3e622a19634064a185147b",
               "exploratory/wave16_track16b_ftheory_p39_moduli/p39_geometry_16b.json")
SRC_16B_HANDOFF = ("8b739c2ef7e5b89cfa3e622a19634064a185147b",
                   "exploratory/wave16_track16b_ftheory_p39_moduli/moduli_handoff.json")


def clean(x):
    """Convert to JSON-safe types: tuple keys -> strings, Fractions -> strings, numpy -> Python."""
    if isinstance(x, dict):
        return {(",".join(map(str, k)) if isinstance(k, tuple) else str(k)): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, Fr):
        return str(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating,)):
        return float(x)
    if isinstance(x, np.ndarray):
        return clean(x.tolist())
    if isinstance(x, (set, frozenset)):
        return sorted(clean(v) for v in x)
    if hasattr(x, "free_symbols"):  # sympy expression or symbol
        return str(x)
    if isinstance(x, (bool, int, float, str)) or x is None:
        return x
    raise TypeError(type(x))


def dump(name, obj):
    (HERE / name).write_text(json.dumps(clean(obj), indent=1, allow_nan=False, sort_keys=False) + "\n")


def git_json(commit, path):
    blob = subprocess.check_output(["git", "show", f"{commit}:{path}"], cwd=HERE)
    return json.loads(blob), hashlib.sha256(blob).hexdigest()


def loose_weights(pic):
    """Expand each non-extremal wall curve as a nonnegative integer combination of the extremal rays."""
    ext = [tuple(e) for e in pic["extremal"]]
    combos = pic["nonextremal_combinations"]

    def expand(v):
        if v in ext:
            return [int(v == e) for e in ext]
        w = [0] * len(ext)
        for u, c in combos[v].items():
            c = Fr(c)
            assert c.denominator == 1 and c >= 0
            w = [x + int(c) * y for x, y in zip(w, expand(tuple(u)))]
        return w

    loose = [tuple(v) for v in pic["distinct"] if tuple(v) not in ext]
    return [expand(v) for v in loose]


def comparison(geo, ctl):
    a, sha_a = git_json(*SRC_16A)
    b, sha_b = git_json(*SRC_16B_GEO)
    h, sha_h = git_json(*SRC_16B_HANDOFF)
    pic = geo["pic"]
    ab = a["base"]
    mine_div = {d["divisor"]: d for d in geo["divisors"]}
    QK = np.array(C._quad(geo)[0]).astype(int).tolist()
    QK16A = [[int(Fr(v) * 2) for v in row] for row in ab["volume_quadratic_forms_half_D_Ba_Bb"]["Kbar"]]
    rows = []

    def row(item, x, a_val, b_val, note=""):
        if x is None:
            agree = None  # not computed by X16B: reported for comparison only
        else:
            agree = (str(x) == str(a_val) or a_val is None) and (str(x) == str(b_val) or b_val is None)
        rows.append(dict(item=item, X16B=x, T16A=a_val, T16B=b_val, agree=agree, note=note))

    row("Kbar^3", geo["K3"], ab["Kbar3"], b["K3"])
    row("c1.c2(B)", geo["Kc2"], ab["c1.c2_B"], b["c2_K"])
    row("h11(B)", 8, ab["h11_B"], b["h11_base"])
    row("maximal cones", len(geo["base"]["cones"]), ab["fan_checks"]["n_max_cones"], len(b["maximal_cones"]))
    row("walls", len(geo["base"]["walls"]), ab["fan_checks"]["n_walls"], len(b["wall_rows"]))
    row("c2.D_i", list(geo["c2_degrees"]), [ab["c2.D_i"][f"D{i}"] for i in range(1, 12)], b["c2_D_degrees"])
    row("Kbar^2.D_i", [mine_div[i]["Kbar2D"] for i in range(1, 12)],
        [ab["Kbar2.D_i"][f"D{i}"] for i in range(1, 12)], [d["K2_D"] for d in b["toric_divisors"]])
    row("Kbar.D_i^2", [mine_div[i]["KbarD2"] for i in range(1, 12)],
        [ab_d["Kbar.D.D"] for ab_d in a["vertical_divisors_E3_data"]], [d["K_D2"] for d in b["toric_divisors"]])
    row("vertical h^{0,q}(D_i hat)", [mine_div[i]["vertical_h0q"] for i in range(1, 12)],
        [[int(v) for v in ab_d["h_0q_Dhat_leray"]] for ab_d in a["vertical_divisors_E3_data"]],
        [d["vertical_h"] for d in b["toric_divisors"]])
    row("rigid chi=1 vertical divisors", sorted(i for i in range(1, 12) if mine_div[i]["vertical_h0q"] == [1, 0, 0, 0]),
        sorted(int(d["divisor"][1:]) for d in a["vertical_divisors_E3_data"] if d["rigid_E3_candidate"]),
        h["auxiliary_toric_instanton_ansatz"]["candidate_divisors"])
    row("divisor classes (Pic basis; D1~D3)", [list(c) for c in pic["classes"]],
        [ab["divisor_classes_in_picard_basis"][f"D{i}"] for i in range(1, 12)], None,
        "16B stores the 11x11 grading instead; its charge rows for D2, D6, D11 match")
    row("Mori generators (sorted)", sorted(map(list, pic["extremal"])),
        sorted(ab["mori_cone_generators_as_functionals_on_picard_basis"]), sorted(h["stretch"]["tight_rows"]))
    row("wall curve classes (sorted, distinct)", sorted(map(list, pic["distinct"])),
        sorted(map(list, {tuple(x) for x in ab["wall_curve_classes_on_picard_basis"]})),
        sorted(h["stretch"]["tight_rows"] + h["stretch"]["loose_rows"]))
    row("Kähler generators (sorted)", sorted(map(list, pic["kahler"])), sorted(ab["kahler_cone_generators_picard_basis"]),
        None, "16B does not serialise its Kähler generators")
    row("Kbar.Ba.Bb matrix", QK, QK16A, None)
    row("J_*", list(ctl["exact"]["J_star"]), None, h["stretch"]["J_star_basis"], "16A does not compute J_*")
    row("loose = combination of tight (weights)", loose_weights(pic), None, h["stretch"]["loose_from_tight"],
        "Lean theorem loose_are_combinations checks these weights")
    row("tau_K min at unit stretch", ctl["exact"]["tauK_star"], None, h["stretch"]["tau_min_at_unit_stretch"])
    hod = geo["hodge"]
    row("chi(Y4)", geo["chern"]["chi"], a["fourfold"]["chi_Y4"], b["fourfold"]["euler"])
    row("(h11,h21,h31,h22)", [hod["h11"], hod["h21"], hod["h31"], hod["h22"]],
        [a["fourfold"]["hodge"][k] for k in ("h11", "h21", "h31", "h22")],
        [b["fourfold"][k] for k in ("h11", "h21", "h31", "h22")])
    row("int c2(Y4)^2 (X16B pushforward)", geo["chern"]["c2sq"], a["fourfold"]["int_c2_squared"], None)
    row("chi/24", str(Fr(geo["chern"]["chi"], 24)), a["fourfold"]["chi_over_24"], h["placeholder_flux"]["chi_over_24"])
    row("half G4^2 (3-family flux)", "5/4", a["flux"]["checks"]["half_G4_squared"], h["placeholder_flux"]["Q_chirality"],
        "X16B: arithmetic 45/(2*18) only")
    row("N_D3 (3-family flux)", 22, a["flux"]["checks"]["N_D3"], h["placeholder_flux"]["N_D3_initial_after_chirality"])
    row("G4 + c2/2 in L_Z", None, a["flux"]["integrality"]["G4_plus_c2half_in_LZ"], None,
        "16A only; 16B checks no integrality; X16B did not reproduce (OPEN)")
    row("N_D3 for certifiably quantised flux (chirality 9)", None, a["flux"]["integrality"]["N_D3_for_lambda"]["3"], None,
        "16A only")
    row("chi_eff (Sen double cover)", ctl["double_cover"]["chi_eff"], None,
        h["weak_coupling_double_cover_sensitivity_only"]["chi_shifted"])
    b26 = next(r for r in h["control_scan"] if r["alpha_inv_tree"] == 26)
    row("GKSW c3 ratio inf at tau=26 times (2 pi)^2 (exact)", ctl["gks"][2]["base_exact"], None, b26["ratio_times_4pi2"],
        "same 45/208; the conversion factor is the disputed part: 16B divides by (2 pi)^2 (0.0054801), "
        "X16B argues (2 pi)^4 (1.39e-4); s = 1 would give 0.216")
    return dict(sources=[dict(commit=SRC_16A[0], path=SRC_16A[1], sha256=sha_a),
                         dict(commit=SRC_16B_GEO[0], path=SRC_16B_GEO[1], sha256=sha_b),
                         dict(commit=SRC_16B_HANDOFF[0], path=SRC_16B_HANDOFF[1], sha256=sha_h)],
                rows=rows, n_rows=len(rows), n_compared=sum(r["agree"] is not None for r in rows),
                n_agree=sum(r["agree"] is True for r in rows))


def main():
    ctl = C.evaluate()
    geo = ctl.pop("geometry")
    dump("x16b_geometry.json", geo)
    dump("x16b_control.json", ctl)
    dump("x16b_running.json", R.evaluate())
    dump("x16b_proton.json", P.evaluate())
    cmp_ = comparison(geo, ctl)
    dump("x16b_comparison.json", cmp_)
    print("comparison rows", cmp_["n_rows"], "agree", cmp_["n_agree"])
    for r in cmp_["rows"]:
        if r["agree"] is False:
            print("DISAGREE", r["item"], r["X16B"], r["T16A"], r["T16B"])


if __name__ == "__main__":
    main()
