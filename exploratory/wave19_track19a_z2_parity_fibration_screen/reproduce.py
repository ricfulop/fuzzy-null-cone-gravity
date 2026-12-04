"""Wave 19 Track 19A: regenerate every results/*.json, results/catalog.tsv and handoff.json
from the track's own modules (exact arithmetic; about one minute on one core)."""
import json
from fractions import Fraction as Fr
from itertools import combinations
from pathlib import Path

import sympy as sp

import catalog
import chow
import f2_engine
import gut_screen
import loci
import matter
import screen_s1
import screen_s2
import tops

HERE = Path(__file__).resolve().parent
RES = HERE / "results"


def js(x):
    if isinstance(x, Fr):
        return str(x)
    if isinstance(x, sp.Basic):
        return str(x)
    if isinstance(x, bool) or x is None or isinstance(x, (int, str)):
        return x
    if isinstance(x, float):
        raise TypeError("floats are not serialised")
    if isinstance(x, dict):
        return {str(k): js(v) for k, v in x.items()}
    if isinstance(x, (list, tuple, set, frozenset)):
        seq = sorted(x, key=str) if isinstance(x, (set, frozenset)) else x
        return [js(v) for v in seq]
    raise TypeError(type(x))


def dump(name, obj):
    text = json.dumps(js(obj), indent=1, sort_keys=True, allow_nan=False) + "\n"
    (RES / name).write_text(text)
    return obj


def engine_checks():
    out = {"blowup_selftests": {k: {"got": g, "expected": e} for k, (g, e) in chow.selftest_blowups().items()}}
    A = chow.Ambient()
    out["plain_F2_b"] = chow.coeffs(-A.push((A.cls["y"] - A.cls["x"]) ** 2 * A.Y))
    for name, ref, pc, pe in (("Y31", tops.Y31, tops.PAPER_Y31, tops.PAPER_EXC_Y31),
                              ("Y32", tops.Y32, tops.PAPER_Y32, tops.PAPER_EXC_Y32)):
        r = f2_engine.analyze(ref["Q2"], ref["Q3"])
        cls = {tops.LABEL[m]: tops.d_class(m, ref["Q2"], ref["Q3"]) for m in tops.MS}
        bif = sorted({c["charge"] for c in r["collision"] if any(c["w_su2"]) and any(c["w_su3"])})
        out[name] = {"l": r["l"], "b": r["b"], "cartan": r["cartan"], "bifundamental_charges": bif,
                     "classes_match_paper": all(tuple(int(c) for c in cls[i]) == pc[i] for i in pc),
                     "factorisation_match_paper": tops.exceptional_factorization(ref["Q2"], ref["Q3"]) == pe,
                     "crepant": f2_engine.crepancy_ok(ref["Q2"], ref["Q3"])}
    # Y32 = Y31 under m1 -> -m1 with S9(Y31) = 2 Kbar - S9(Y32) - W2
    ok = True
    for m in tops.MS:
        c = tops.d_class(m, tops.Y32["Q2"], tops.Y32["Q3"])
        mapped = (c[0] + 2 * c[2], c[1], -c[2], c[3] - c[2], c[4])
        target = tops.d_class((-m[0], m[1]), tops.Y31["Q2"], tops.Y31["Q3"])
        ok = ok and tuple(mapped) == tuple(target)
    out["Y32_equals_Y31_map"] = ok
    combos = tops.all_combinations()
    orbs = tops.d4_orbits(combos)
    out["n_su2_tops"] = len(tops.su2_tops())
    out["n_su3_tops"] = len(tops.su3_tops())
    out["d4_orbits"] = sorted([[len(o), sorted({tops.geometric_class(*p) for p in o})] for o in orbs])
    out["all_crepant"] = all(f2_engine.crepancy_ok(q2, q3) for q2, q3 in combos)
    out["fiber_blowups"] = {}
    for key, centre in (("d8_off", ("x", "s")), ("d3_off", ("t", "y"))):
        r = f2_engine.b_with_fiber_blowup(tops.Y31["Q2"], tops.Y31["Q3"], centre)
        out["fiber_blowups"][key] = {"b": r["b"], "fiber_degree_zero": r["fiber_degree_zero"],
                                     "new_ray": r["new_ray"], "sequences": r["sequences"]}
    return out


def spectra():
    out = {}
    q3ref, q2ref = tops.su3_tops()[0], tops.su2_tops()[0]
    for q2 in tops.su2_tops():
        r = f2_engine.analyze(q2, q3ref)
        ms, reps = matter.charge_spectrum(q2, "e", r["l"])
        gen = [x for x in ms if x["type"] == "generic"]
        out["SU2 " + str(q2)] = {"l": {k: v for k, v in r["l"].items() if k.startswith("e")}, "reps": reps,
                                 "generic_node_charges_zero": all(x["charge"] == 0 for x in gen),
                                 "class": "axis" if 0 in (q2[1][0] - q2[0][0], q2[1][1] - q2[0][1]) else "diagonal"}
    for q3 in tops.su3_tops():
        r = f2_engine.analyze(q2ref, q3)
        ms, reps = matter.charge_spectrum(q3, "f", r["l"])
        gen = [x for x in ms if x["type"] == "generic"]
        out["SU3 " + str(q3)] = {"l": {k: v for k, v in r["l"].items() if k.startswith("f")}, "reps": reps,
                                 "generic_node_charges_zero": all(x["charge"] == 0 for x in gen)}
    return out


def paper_matter_polys():
    """1807.01320 eq:matter_curves_equations_top3 with w2 = w3 = 1 (the cross term of g_{2_1} read as -2 d10 d5 d7 d8)."""
    d = {i: sp.Symbol("d%d" % i) for i in (1, 2, 3, 5, 6, 7, 8, 9, 10)}
    return {
        "2_1": d[10] * d[6] ** 2 * d[8] - d[10] * d[5] * d[6] * d[9] - d[6] * d[7] * d[8] * d[9] + d[5] * d[7] * d[9] ** 2
        + d[10] ** 2 * d[5] ** 2 - 2 * d[10] * d[5] * d[7] * d[8] + d[7] ** 2 * d[8] ** 2,
        "2_2": d[1] * d[3] * d[6] ** 2 - d[1] * d[2] * d[6] * d[7] + d[1] ** 2 * d[7] ** 2
        + d[2] ** 2 * d[5] * d[7] - d[2] * d[3] * d[5] * d[6] - 2 * d[1] * d[3] * d[5] * d[7] + d[3] ** 2 * d[5] ** 2,
        "3_1": d[1], "3_2": d[10] * d[6] - d[7] * d[9],
        "3_3": d[3] * d[6] ** 2 - d[2] * d[6] * d[7] + d[1] * d[7] ** 2,
        "3_4": d[6] ** 2 * d[8] - d[5] * d[6] * d[9] + d[1] * d[9] ** 2,
    }


def matter_loci():
    r = f2_engine.analyze(tops.Y31["Q2"], tops.Y31["Q3"])
    rows = []
    for which in ("e", "f"):
        for x in loci.loci(tops.Y31["Q2"], tops.Y31["Q3"], which, r["l"]):
            poly = x["locus"]
            if poly.startswith("d") and poly[1:].isdigit():
                expr = sp.Symbol(poly)
            else:
                rename = {}
                for m in tops.MS:
                    rename[sp.Symbol("c_%d_%d" % (m[0] + 5, m[1] + 5))] = sp.Symbol("d%d" % tops.LABEL[m])
                expr = sp.sympify(poly).subs(rename)
            rows.append({"top": which, "node": x["node"], "type": x["type"], "charge": x["charge"],
                         "weights": x["weights"], "locus": sp.expand(expr), "monomial_class": x["cls"],
                         "common_power_of_other_w": x["other_power"], "class": x["residual_cls"],
                         "class_at_F5_canonical_in_Kbar": loci.evaluate(x["residual_cls"], loci.CANONICAL_F5)})
    paper = paper_matter_polys()
    found = {str(sp.expand(r_["locus"])) for r_ in rows}
    match = {k: any(sp.expand(v - sp.sympify(f)) == 0 or sp.expand(v + sp.sympify(f)) == 0 for f in found)
             for k, v in paper.items()}
    empty = sorted({"%s %s (%s)" % (r_["top"], r_["node"], r_["locus"]) for r_ in rows
                    if r_["class_at_F5_canonical_in_Kbar"] == 0})
    return {"rows": rows, "paper_polys_matched": match,
            "all_nonempty_at_F5_canonical": all(r_["class_at_F5_canonical_in_Kbar"] > 0 for r_ in rows),
            "empty_at_F5_canonical": empty,
            "n_distinct_loci": len({str(r_["locus"]) for r_ in rows}),
            "n_distinct_loci_nonempty_at_F5_canonical": len({str(r_["locus"]) for r_ in rows
                                                             if r_["class_at_F5_canonical_in_Kbar"] > 0})}


def f5_canonical():
    """At v(W) = 1 and vK = 1 without d8 the (v7, v9) polygon is one point; zero-volume
    effective classes are trivial at a Kaehler point, which fixes every class."""
    classes = {tops.LABEL[m]: tops.d_class(m, tops.Y31["Q2"], tops.Y31["Q3"]) for m in tops.MS}
    rows = [(lab, Fr(c[1]), Fr(c[2]), Fr(c[0]) + Fr(c[3]) + Fr(c[4])) for lab, c in classes.items() if lab != 8]
    verts = set()
    for a, b in combinations(rows, 2):
        det = a[1] * b[2] - a[2] * b[1]
        if det == 0:
            continue
        v7 = (-a[3] * b[2] + a[2] * b[3]) / det
        v9 = (-a[1] * b[3] + a[3] * b[1]) / det
        if all(r[1] * v7 + r[2] * v9 + r[3] >= 0 for r in rows):
            verts.add((v7, v9))
    pt = sorted(verts)[0]
    zero = [lab for lab, c in classes.items() if lab != 8
            and Fr(c[0]) + Fr(c[1]) * pt[0] + Fr(c[2]) * pt[1] + Fr(c[3]) + Fr(c[4]) == 0]
    Kb, S7, S9, W2, W3 = sp.symbols("Kbar S7 S9 W2 W3")
    eqs = [c[0] * Kb + c[1] * S7 + c[2] * S9 + c[3] * W2 + c[4] * W3 for lab, c in classes.items() if lab in zero]
    sol = sp.solve(eqs, [S7, S9, W2, W3], dict=True)
    d8 = classes[8]
    d8cls = sp.expand((d8[0] * Kb + d8[1] * S7 + d8[2] * S9 + d8[3] * W2 + d8[4] * W3).subs(sol[0]))
    return {"vertices_at_vK_1": sorted(verts), "unique_point": len(verts) == 1, "v7_v9": pt,
            "zero_volume_classes": sorted(zero), "class_solution": sol[0], "d8_class": d8cls,
            "ratio": screen_s1.ratio(Fr(1), Fr(1), Fr(1, 2), Fr(2, 3)),
            "sin2": screen_s1.sin2_from_ratio(screen_s1.ratio(Fr(1), Fr(1), Fr(1, 2), Fr(2, 3)))}


def s1_results(eng):
    r = screen_s1.run()
    keep = ("Q2", "Q3", "class", "crepant", "l", "b", "c2", "c3", "classes", "vK_min", "vertex", "tight",
            "pair_bound", "pair_m", "pair_bound_sharp", "triplet_charges_3rep", "doublet_charges", "sm_lambdas",
            "lambda", "ratio_min", "vK_star", "unification_feasible", "qsm_formal_ratio", "qsm_formal_sin2",
            "formal_ratio_min_lam1", "formal_vK_star_lam1", "formal_ratio_min_lam1_2", "formal_vK_star_lam1_2")
    combos = [{k: c[k] for k in keep if k in c} for c in r["combos"]]
    paper = {k: {kk: v[kk] for kk in keep if kk in v} for k, v in r["paper"].items()}
    esc = r["escapes"]
    # escapes with the height pairing recomputed in the blown-up geometry (same b)
    y31_b = (Fr(2), Fr(0), Fr(0), Fr(-1, 2), Fr(-2, 3))
    for key in esc:
        esc[key]["b_recomputed"] = eng["fiber_blowups"][key]["b"]
        esc[key]["b_recomputed_unchanged"] = tuple(Fr(x) for x in eng["fiber_blowups"][key]["b"]) == y31_b
    return {"combos": combos, "paper": paper, "y31_slice": r["y31_slice"], "escapes": esc,
            "threshold_needed_class_i": Fr(11, 5) - 1}


def gut_results():
    r = gut_screen.run()
    for b in r["bases"]:
        b.pop("nef_KS2_zero", None)
    return r


def main():
    RES.mkdir(exist_ok=True)
    eng = dump("engine_checks.json", engine_checks())
    s1 = dump("s1_unification_lp.json", s1_results(eng))
    f5 = dump("f5_canonical_point.json", f5_canonical())
    spec = dump("matter_spectra.json", spectra())
    lc = dump("y31_matter_loci.json", matter_loci())
    s2 = dump("s2_selection_rules.json", screen_s2.run())
    gut = dump("s3_gut_screen.json", gut_results())
    ci = [c for c in s1["combos"] if c["class"] == "i"]
    cii = [c for c in s1["combos"] if c["class"] == "ii"]
    ciii = [c for c in s1["combos"] if c["class"] == "iii"]
    numbers = {
        "class_i_ratio": str(min(c["ratio_min"] for c in ci)),
        "y31_slice_ratio": str(s1["y31_slice"]["ratio_min"]),
        "class_ii_formal_half": str(min(c["formal_ratio_min_lam1_2"] for c in cii)),
        "class_iii_formal_half": str(min(c["formal_ratio_min_lam1_2"] for c in ciii)),
        "d3_off_ratio": str(s1["escapes"]["d3_off"]["formal_ratio_min_same_b"]),
        "toric_S_count": str(sum(len(b["toric_lemma"]) for b in gut["bases"])),
    }
    entries = catalog.build(numbers)
    dump("catalog.json", entries)
    (RES / "catalog.tsv").write_text(catalog.tsv(entries))
    handoff = {
        "track": "wave19-track19a-z2-parity-fibration-screen",
        "verdict_best_candidate": "OBSTRUCTED",
        "best_candidate": "G01 SU(5) x Z2 tau_{4,1} (R-parity), GUT-derived",
        "sm_direct_status": "NONE-IN-CATALOG passes S1 with an exact Z2",
        "recommendation": "HOLD (scoped); KILL recommended for generic-Z2 F2 SM-direct matter parity",
        "wave20_decisive": "F5-type d8 == 0 parent of Y31 at (W2,W3,S7,S9) = (Kbar,Kbar,2Kbar,0): full U(1)_Y x U(1)' "
                           "matter spectrum and charge table (the Y31 u^c curve 3bar_1 = {w3}.{d1} is empty there), then a quantised "
                           "three-family G4 on one tau_* hit base giving U(1)' a Stueckelberg mass with a Z2 remnant",
        "none_in_catalog_option": "(ii)",
        "none_in_catalog_option_detail": "QSM-like W2 = W3 = Kbar with an extra U(1)' (F5 parent of Y31) against dimension-4 "
                                         "operators; (i) rejected: class (i) needs 6/5 against <= 5 percent cited thresholds; "
                                         "(iii) applies to the strict Z2 line if Wave 20 fails",
        "n_top_combinations": len(s1["combos"]),
        "d4_orbit_sizes": sorted(o[0] for o in eng["d4_orbits"]),
        "class_i_min_ratio": numbers["class_i_ratio"],
        "class_i_vK_min": str(min(c["vK_min"] for c in ci)),
        "class_i_vK_star": str(ci[0]["vK_star"]),
        "y31_slice_min_ratio": numbers["y31_slice_ratio"],
        "class_ii_vK_min": str(min(c["vK_min"] for c in cii)),
        "class_iii_vK_min": str(min(c["vK_min"] for c in ciii)),
        "class_ii_iii_sm_lambdas": sorted({str(x) for c in cii + ciii for x in c["sm_lambdas"]}),
        "class_ii_formal_half_min_ratio": numbers["class_ii_formal_half"],
        "class_iii_formal_half_min_ratio": numbers["class_iii_formal_half"],
        "qsm_formal_sin2_class_i": str(ci[0]["qsm_formal_sin2"]),
        "b_class_i": [str(x) for x in ci[0]["b"]],
        "b_class_ii_iii": [str(x) for x in cii[0]["b"]],
        "d8_off_min_ratio": str(s1["escapes"]["d8_off"]["formal_ratio_min_same_b"]),
        "d3_off_min_ratio": numbers["d3_off_ratio"],
        "f5_canonical_point": {"S7": "2Kbar", "S9": "0", "W2": "Kbar", "W3": "Kbar",
                               "d8_class": str(f5["d8_class"]), "unique": f5["unique_point"], "ratio": str(f5["ratio"]),
                               "sin2": str(f5["sin2"])},
        "threshold_needed_class_i": str(s1["threshold_needed_class_i"]),
        "toric_gut_divisors_checked": int(numbers["toric_S_count"]),
        "toric_gut_divisors_with_flux": sum(1 for b in gut["bases"] for t in b["toric_lemma"] if not t["ker_iota_star_zero"]),
        "hit_bases_kbar_nef": all(b["Kbar_min_curve_degree"] >= 0 for b in gut["bases"]),
        "min_K2S_over_nef_classes": min(b["min_K2S_nef"] for b in gut["bases"]),
        "p3_nonflat_min_points": min(row["nonflat_points"] for row in gut["p3"]),
        "s2_pass": sorted(k for k, v in s2.items() if v["S2_pass"]),
        "s2_fail": sorted(k for k, v in s2.items() if not v["S2_pass"]),
        "y31_loci_match_paper": all(lc["paper_polys_matched"].values()),
        "f5_canonical_empty_matter_loci": lc["empty_at_F5_canonical"],
        "f5_canonical_nonempty_loci": "%d/%d" % (lc["n_distinct_loci_nonempty_at_F5_canonical"], lc["n_distinct_loci"]),
        "hit_bases_Kbar3": [b["Kbar3"] for b in gut["bases"]],
        "hit_bases_h11": [len(b["toric_lemma"]) - 3 for b in gut["bases"]],
        "catalog_size": len(entries),
        "spend_usd": 0,
        "pushed": False,
    }
    (HERE / "handoff.json").write_text(json.dumps(handoff, indent=1, sort_keys=True, allow_nan=False) + "\n")
    return handoff


if __name__ == "__main__":
    h = main()
    for k, v in sorted(h.items()):
        print(k, "=", v)
