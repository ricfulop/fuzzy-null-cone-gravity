"""Build the tau_* handoff tau_star_scan.json from the stored scan and certificates.

Inputs (all produced by scripts in this folder):
  results/p39_frst.json          complete FRST enumeration of the P39 polytope (p39_frst.py)
  results/tau_scan_raw.jsonl     one row per polytope of the four QSM families (tau_scan.py)
  results/tau_certificates.json  independent re-derivation + exact certificates (tau_certify.py)
  results/hit_bases.json         every scanned FRST with tau_* <= 24, with flux checks (tau_certify.py)
  results/lean_check.json        Lean status (lean_check.py)
build() is deterministic and pure (no recomputation), so the test file can rebuild the
handoff and compare it field by field with the serialized one.
"""
from __future__ import annotations

import json
import os
from fractions import Fraction as Fr

import tau_scan as TS

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
OUT = os.path.join(HERE, "tau_star_scan.json")
THRESH = Fr(24)
KILL_LINE = Fr(26)

DEFINITION = ("tau_*(B) = min { (1/2) Kbar . J^2 : J in H^2(B,R), J . C >= 1 for every Mori generator C }; "
              "Kbar = c1(B). Variant 'walls': the same with every torus-invariant curve class.")
METHOD = ("Exact. The minimum is attained at a vertex of P = {J : J.C >= 1} (q(J) = Kbar.J^2 is Lorentzian on "
          "the K3 surface S in |Kbar|, sqrt(q) is concave on the positive cone and P = conv(vertices) + Nef). "
          "Upper bound: exact feasible vertex J_* (successive linearisation + exact reconstruction from its "
          "active set). Lower bound: exact Handelman/copositive certificate "
          "q(y) - 2 tau = sum_i mu_i L_i(y) + sum_{i<=j} p_ij L_i(y) L_j(y), mu, p >= 0, L_i = C_i.y - 1, "
          "verified identically in exact rationals. certified = (upper bound == lower bound). "
          "Small cases (P39) additionally by exact double-description vertex enumeration.")
ENUMERATION = ("Polytopes: the Kreuzer-Skarke 3D reflexive list (Sage polytopes_db-20170220, 4319 polytopes). "
               "The list polytope is the fan polytope of B (rays = its boundary points); a base family is the set "
               "with Kbar^3 = 2 |boundary points of the polar (anticanonical) polytope| - 4, giving 274 (30), 373 (18), 54 (10), 7 (6) polytopes. "
               "Fine star triangulations = products of fine triangulations of the facets (every facet is at "
               "lattice distance 1, so fine facet triangulations are unimodular and the fan is smooth). "
               "Regularity (projectivity) is decided exactly: an ample class or a Farkas certificate.")
SAMPLING_RULE = (f"Every polytope of each family is visited. Fine facet triangulations are enumerated "
                 f"exhaustively up to {TS.FACET_CAP} per facet. If the product of the facet counts is <= "
                 f"{TS.EXHAUSTIVE_MAX} (and no facet hit the cap), every fine star triangulation is built, "
                 f"merged up to lattice automorphisms of the polytope, and its regularity decided: mode "
                 f"'exhaustive' (complete for that polytope). Otherwise {TS.DRAWS} seeded random height vectors "
                 f"(Python random.Random(seed = Sage index); h(p) = s * 10^4 * |p|^2 + U[0, 10^6), "
                 f"s cycling through 8, 16, 32, 64, 128, 512; lower hull with the origin at -infinity) give "
                 f"regular fine star triangulations; non-fine draws are discarded; automorphism-equivalent ones "
                 f"merged; the first KEEP classes in draw order are kept, KEEP = {TS.KEEP}: mode 'sampled' "
                 f"(incomplete for that polytope).")


def fr(x):
    return Fr(x) if x is not None else None


def quantiles(vals):
    v = sorted(vals)
    n = len(v)

    def q(p):  # nearest-rank quantile: the ceil(p n)-th smallest value
        k = max(1, -(-p.numerator * n // p.denominator))
        return str(v[k - 1])

    return {"min": str(v[0]), "q10": q(Fr(1, 10)), "q25": q(Fr(1, 4)), "median": q(Fr(1, 2)),
            "q75": q(Fr(3, 4)), "q90": q(Fr(9, 10)), "max": str(v[-1])}


def load_raw():
    with open(os.path.join(RES, "tau_scan_raw.jsonl")) as fh:
        return [json.loads(line) for line in fh]


def load(name):
    with open(os.path.join(RES, name)) as fh:
        return json.load(fh)


def p39_block(p39, certs, lean):
    rows = p39["frsts"]
    proj = [r for r in rows if r["projective"]]
    pin = next(c for c in certs if c["name"] == "P39_pinned")
    lean_ok = lean["base"]["exit"] == 0 and lean["base"]["warnings"] == 0
    return {
        "identification": p39["identification"],
        "n_facets": len(p39["facets"]),
        "facet_fine_triangulation_counts": p39["facet_fine_triangulation_counts"],
        "brute_force_cross_check_agrees": p39["brute_force_agrees"],
        "n_lattice_automorphisms": p39["n_automorphisms"],
        "n_fine_star_triangulations": p39["n_fine_star_triangulations"],
        "n_frst": p39["n_frst"],
        "completeness": p39["completeness"],
        "frsts": [{
            "is_pinned_16A_fan": r["is_pinned_16A_fan"], "Kbar3": r["Kbar3"], "c1c2": r["c1c2"],
            "n_mori": r["mori"]["n_curves"], "n_wall_classes": r["n_wall_classes"],
            "tau_star_mori": r["mori"]["tau_star"], "tau_star_walls": r["walls"]["tau_star"],
            "certified_exact": r["mori"]["certified_exact"] and r["walls"]["certified_exact"],
            "n_vertices_of_P_mori": r["mori"]["n_vertices_of_P"],
            "minimisers_basis": r["mori"]["minimizers_basis"],
            "basis_rays_1based": r["basis_rays_1based"],
            "binding_curves_1based_2cones": r["mori"]["binding"],
            "n_binding": len(r["mori"]["binding"]),
        } for r in proj],
        "tau_star": proj[0]["mori"]["tau_star"] if len(proj) == 1 else None,
        "J_star_divisor_form": pin["J_divisor"],
        "lean_certified": lean_ok and any(t == "P39_tau_lower" for t in lean["base"]["theorems"]),
    }


def per_frst_rows(raw):
    out = []
    for row in raw:
        for k, f in enumerate(row["frsts"]):
            rec = {"index": row["index"], "Kbar3": row["kbar3"], "frst": k, "mode": row["mode"],
                   "h11": f["h11"], "projective": f["projective"]}
            if f["projective"]:
                rec.update({"tau_star": f["tau_mori"], "tau_lb": f["tau_mori_lb"], "certified": f["certified"],
                            "tau_walls": f["tau_walls"], "tau_walls_certified": f["tau_walls_certified"],
                            "n_mori": f["n_mori"], "n_wall_classes": f["n_wall_classes"],
                            "basis_rays": f["basis_rays"], "J_basis": f["J_basis"],
                            "binding_curves_2cones": f["binding_mori"]})
            out.append(rec)
    return out


def family_stats(raw, k3):
    rows = [r for r in raw if r["kbar3"] == k3]
    fr_all = [(r["index"], k, f) for r in rows for k, f in enumerate(r["frsts"])]
    proj = [(i, k, f) for i, k, f in fr_all if f["projective"]]
    taus = [Fr(f["tau_mori"]) for _, _, f in proj]
    pmin = {}
    for i, _, f in proj:
        t = Fr(f["tau_mori"])
        pmin[i] = min(pmin.get(i, t), t)
    best = min(proj, key=lambda x: Fr(x[2]["tau_mori"])) if proj else None
    uncert = sum(1 for _, _, f in proj if not f["certified"])
    lbs = [Fr(f["tau_mori"]) if f["certified"] else Fr(f["tau_mori_lb"]) for _, _, f in proj]
    walls_diff = sum(1 for _, _, f in proj if Fr(f["tau_walls"]) != Fr(f["tau_mori"]))
    s = {
        "Kbar3": k3,
        "n_polytopes": len(rows),
        "n_exhaustive": sum(r["mode"] == "exhaustive" for r in rows),
        "n_sampled": sum(r["mode"] == "sampled" for r in rows),
        "n_facet_cap_hit": sum(bool(r["facet_cap_hit"]) for r in rows),
        "n_frst_analysed": len(fr_all),
        "n_projective": len(proj),
        "n_nonprojective_fine_star": len(fr_all) - len(proj),
        "n_polytopes_without_frst_found": sum(1 for r in rows if r["index"] not in pmin),
        "n_uncertified": uncert,
        "uncertified_brackets": [{"index": i, "frst": k, "tau_lb": f["tau_mori_lb"], "tau_ub": f["tau_mori"],
                                  "recovery": f.get("recovery")} for i, k, f in proj if not f["certified"]],
        "min_certified_lower_bound": str(min(lbs)) if lbs else None,
        "n_walls_variant_differs": walls_diff,
        "tau_star_quantiles_all_frst": quantiles(taus) if taus else None,
        "tau_star_quantiles_per_polytope_min": quantiles(list(pmin.values())) if pmin else None,
        "min_tau_star": str(min(taus)) if taus else None,
        "argmin": {"index": best[0], "frst": best[1]} if best else None,
        "n_frst_le_24": sum(1 for t in taus if t <= THRESH),
        "n_frst_le_26": sum(1 for t in taus if t <= KILL_LINE),
        "n_polytopes_min_le_24": sum(1 for t in pmin.values() if t <= THRESH),
        "n_polytopes_min_le_26": sum(1 for t in pmin.values() if t <= KILL_LINE),
        "n_polytopes_min_le_84": sum(1 for t in pmin.values() if t <= 84),
    }
    complete = s["n_sampled"] == 0
    if s["n_frst_le_24"]:
        s["family_status"] = "HIT: certified tau_* <= 24 on at least one FRST"
    elif lbs and min(lbs) > KILL_LINE:
        s["family_status"] = ("all analysed FRSTs certified tau_* > 26 (exact lower bounds)" +
                              (" (enumeration complete)" if complete else
                               " (scoped: enumeration incomplete on sampled polytopes)"))
    else:
        s["family_status"] = "no FRST <= 24 found; minimum in (24, 26] or uncertified rows"
    return s


def hit_block(c):
    ff = c["flux_necessary_conditions"]
    return {
        "name": c["name"], "polytope_index_sage": c["polytope_index_sage"], "frst_mode": c["frst_mode"],
        "Kbar3": c["Kbar3"], "h11": c["h11"], "c1c2": c["c1c2"], "chi_Y": ff["chi_Y"],
        "points": c["points"], "cones": c["cones"], "basis_rays": c["basis_rays"],
        "n_mori": c["n_mori"], "n_wall_classes": c["n_wall_classes"],
        "tau_star": c["tau_star"], "tau_lb": c["tau_lb"], "certified_exact": Fr(c["tau_star"]) == Fr(c["tau_lb"]),
        "tau_walls_equal": c["tau_walls_equal"],
        "J_basis": c["J_basis"], "J_divisor": c["J_divisor"],
        "binding_curves_2cones": c["binding_curves_2cones"],
        "divisor_volumes": c["divisor_volumes"],
        "stack_volume_SU3_SU2": c["stack_volume_SU3_SU2"],
        "certificate_size": {"n_mu_nonzero": sum(1 for m in c["mu"] if Fr(m) != 0), "n_p_terms": len(c["p"])},
        "flux_necessary_conditions": ff,
    }


def build():
    raw = load_raw()
    p39 = load("p39_frst.json")
    certs = load("tau_certificates.json")
    hits = load("hit_bases.json")
    lean = load("lean_check.json")
    fams = {str(k): family_stats(raw, k) for k in TS.FAMILIES}
    lean_thms = set(lean["base"]["theorems"])
    lean_ok = lean["base"]["exit"] == 0 and lean["base"]["warnings"] == 0 and lean["base"]["axioms_ok"]
    hb = [hit_block(c) for c in sorted(hits, key=lambda c: (Fr(c["tau_star"]), c["name"]))]
    for h in hb:
        h["lean_certified"] = lean_ok and f"{h['name']}_tau_lower" in lean_thms
    certified_hits = [h for h in hb if h["certified_exact"] and Fr(h["tau_star"]) <= THRESH]
    all_taus = [Fr(f["tau_mori"]) for r in raw for f in r["frsts"] if f["projective"]]
    verdict = "PASS" if certified_hits else ("HOLD" if all_taus and min(all_taus) < 84 else "KILL")
    return {
        "task": "Wave 17 Track 17B, tasks 2-3: tau_* over the FRSTs of P39 and over the QSM bases",
        "definition": DEFINITION,
        "method": METHOD,
        "enumeration": ENUMERATION,
        "sampling_rule": SAMPLING_RULE,
        "verdict": verdict,
        "verdict_rule": "PASS = >= 1 base certified with tau_* <= 24; HOLD = min in (24, 84) or incomplete; "
                        "KILL = certified tau_* > 26 on all enumerated bases of a family (scoped)",
        "headline": {
            "p39_n_frst": p39["n_frst"],
            "p39_tau_star": p39_block(p39, certs, lean)["tau_star"],
            "n_polytopes_scanned": len(raw),
            "n_frst_analysed": sum(len(r["frsts"]) for r in raw),
            "n_frst_projective": len(all_taus),
            "global_min_tau_star": str(min(all_taus)) if all_taus else None,
            "n_certified_hits_le_24": len(certified_hits),
            "hit_names": [h["name"] for h in certified_hits],
            "hit_taus": [h["tau_star"] for h in certified_hits],
            "hit_Kbar3": sorted({h["Kbar3"] for h in certified_hits}),
            "all_hits_lean_certified": all(h["lean_certified"] for h in certified_hits),
            "all_rows_certified_exact": all(f["certified"] for r in raw for f in r["frsts"] if f["projective"]),
            "n_rows_bracketed_only": sum(1 for r in raw for f in r["frsts"] if f["projective"] and not f["certified"]),
            "bracketed_rows": [{"index": r["index"], "frst": k, "Kbar3": r["kbar3"], "tau_lb": f["tau_mori_lb"],
                                "tau_ub": f["tau_mori"]} for r in raw for k, f in enumerate(r["frsts"])
                               if f["projective"] and not f["certified"]],
            "n_rows_recovered": sum(1 for r in raw for f in r["frsts"] if f.get("recovery", {}).get("closed")),
            "global_min_is_certified": bool(all_taus) and all(
                (Fr(f["tau_mori"]) if f["certified"] else Fr(f["tau_mori_lb"])) >= min(all_taus)
                for r in raw for f in r["frsts"] if f["projective"]) and any(
                f["certified"] and Fr(f["tau_mori"]) == min(all_taus)
                for r in raw for f in r["frsts"] if f["projective"]),
            "walls_variant_equal_everywhere": all(Fr(f["tau_walls"]) == Fr(f["tau_mori"])
                                                  for r in raw for f in r["frsts"] if f["projective"]),
        },
        "p39": p39_block(p39, certs, lean),
        "families": fams,
        "hits_le_24": hb,
        "flux_label": "necessary pairings only (chiralities, D3 tadpole, transversality, x in L^#, Wu parity); "
                      "integrality of G4 on the hit bases (x of order 5 mod L) is not decided",
        "per_frst": per_frst_rows(raw),
        "per_frst_fields": {"index": "Sage polytopes_db-20170220 index of the base polytope",
                            "binding_curves_2cones": "each binding Mori generator as the list of torus-invariant "
                                                     "curves (2-cones, 0-based into the polytope's points) in "
                                                     "its class",
                            "J_basis": "minimiser J_* in the Pic basis D_{basis_rays}"},
        "points_by_index": {str(r["index"]): r["points"] for r in raw},
        "sources": ["results/p39_frst.json", "results/tau_scan_raw.jsonl", "results/tau_certificates.json",
                    "results/hit_bases.json", "results/lean_check.json"],
    }


def main():
    out = build()
    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=None, separators=(",", ":"), allow_nan=False)
        fh.write("\n")
    print(json.dumps({"verdict": out["verdict"], **out["headline"]}, indent=1))
    for k, s in out["families"].items():
        print(k, {x: s[x] for x in ("n_polytopes", "n_exhaustive", "n_sampled", "n_projective", "min_tau_star",
                                    "n_frst_le_24", "n_polytopes_min_le_26", "family_status")})


if __name__ == "__main__":
    main()
