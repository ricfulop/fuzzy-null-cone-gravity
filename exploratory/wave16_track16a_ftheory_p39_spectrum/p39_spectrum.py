"""Tasks 3-5: assemble the charged spectrum and Yukawa handoff (p39_spectrum_handoff.json).

Pure Python: reads the exact/mod-p certificates written by smoothness_check.py,
curve_singularities.py, curve_cohomology.py and curve_sections.py, recomputes the
bookkeeping (genus, degree, chi) and the 7-brane stack cohomology with the exact toric
engine, and records what is certified, what is numerical and what is open.
"""
from __future__ import annotations

import json
from fractions import Fraction as Fr
from math import gcd
from pathlib import Path

import p39_base as pb
import p39_fourfold as f
import toric_cohomology as T
import toric_core as tc

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
KBAR3 = 18

CURVES = {
    "(3,2)_1/6": {"locus": "V(s3, s9)", "d": (1, 1), "field": "Q (quark doublets)", "target": [3, 0]},
    "(3b,1)_-2/3": {"locus": "V(s5, s9)", "d": (1, 1), "field": "u^c", "target": [3, 0]},
    "(1,1)_1": {"locus": "V(s1, s5)", "d": (1, 1), "field": "e^c", "target": [3, 0]},
    "(1,2)_-1/2": {"locus": "V(s3, P_H), P_H = s2 s5^2 + s1 (s1 s9 - s5 s6)", "d": (1, 3),
                   "field": "L, H_d (h0) and H_u (h1)", "target": [4, 1]},
    "(3b,1)_1/3": {"locus": "V(s9, P_R), P_R = s3 s5^2 + s6 (s1 s6 - s2 s5)", "d": (1, 3),
                   "field": "d^c", "target": [3, 0]},
}

YUKAWA = [
    {"name": "Y1", "locus": "V(s3, s5, s9)", "coupling": "(3,2)_1/6 (3b,1)_-2/3 (1,2)_-1/2 -> Q u^c H_u", "role": "up-type"},
    {"name": "Y2", "locus": "V(s3, s9, s1 s6 - s2 s5)", "coupling": "(3,2)_1/6 (3b,1)_1/3 (1,2)_-1/2 -> Q d^c H_d (and Q d^c L)", "role": "down-type"},
    {"name": "Y4", "locus": "V(s1, s3, s5)", "coupling": "(1,2)_-1/2 (1,2)_-1/2 (1,1)_1 -> L e^c H_d (and L L e^c)", "role": "lepton"},
    {"name": "Y6", "locus": "V(s1, s5, s9)", "coupling": "(3b,1)_-2/3 (3b,1)_1/3 (1,1)_1", "role": "exotic-type (no MSSM Higgs)"},
    {"name": "Y3", "locus": "V(s3, s6, s9)", "coupling": "(3,2)_1/6 (3,2)_1/6 (3b,1)_1/3", "role": "baryon-number violating type"},
    {"name": "Y5", "locus": "V(s5, s6, s9)", "coupling": "(3b,1)_1/3 (3b,1)_1/3 (3b,1)_-2/3 -> u^c d^c d^c", "role": "R-parity violating (lambda'')"},
]


def load(name):
    return json.loads((DATA / name).read_text())


def genus(d1, d2):
    return 1 + KBAR3 * (d1 + d2 - 1) * d1 * d2 // 2


def stack_cohomology():
    """h^q(O_S) for S = V(s) in |Kbar| via 0 -> O(-Kbar) -> O -> O_S -> 0 (exact toric cohomology)."""
    hO = T.cohomology([0] * 11)
    hm = T.cohomology([-1] * 11)
    # H^q(O_S) = H^q(O_B) for q = 0, 1 and H^2(O_S) = H^3(O(-Kbar)) when the connecting maps vanish;
    # here hO = (1,0,0,0) and hm = (0,0,0,1), so the sequence splits into 0 -> H^0(O) -> H^0(O_S) -> 0 etc.
    assert hO == [1, 0, 0, 0] and hm == [0, 0, 0, 1]
    return {"h^q(O_B)": hO, "h^q(O_B(-Kbar))": hm, "h^q(O_S)": [1, 0, 1], "K_S": "O_S (adjunction: (K_B + Kbar)|_S = 0)",
            "surface": "smooth K3 (certified smooth over GF(p), two primes)"}


def toric_degree_lattice():
    """Degrees of toric divisor restrictions on the curves: genus-10 curves (Kbar^2.D_i) and genus-82 curves (3 Kbar^2.D_i)."""
    K = pb.Kbar()
    degs = [int(pb.integrate(tc.p_mul(pb.D(i), tc.p_mul(K, K)))) for i in range(1, 12)]
    g10 = 0
    for d in degs:
        g10 = gcd(g10, d)
    degs82 = [3 * d for d in degs]
    g82 = 0
    for d in degs82:
        g82 = gcd(g82, d)
    # Yukawa-point divisors on the genus-82 curves: 18 points each (Y1, Y4, Z12 = V(s1,s2,s3)) or 36 (Y2)
    g82_all = gcd(g82, 18)
    return {"Kbar^2.D_i": degs, "gcd_genus10": g10, "deg_on_genus82_curves": degs82, "gcd_genus82_toric": g82,
            "gcd_genus82_toric_and_yukawa_divisors": g82_all}


def build():
    smooth = load("smoothness_certificates.json")
    sing = load("curve_singularities.json")
    coh = load("curve_cohomology_genus10.json")
    secs = load("curve_sections_genus10.json")
    fc = f.flux_checks()
    lat = toric_degree_lattice()

    upper = {}
    for r in coh["results"]:
        if r["field"].startswith("Finite Field"):
            key = (r["curve"], r["name"])
            upper.setdefault(key, {})[r["field"].split()[-1]] = [r["h0"], r["h1"]]
    lower = {}
    name_of = {"2D6 (~4f+2t)": "2D6", "2D11 (~4f+t)": "2D11", "D6+D11 (~4f)": "D6+D11",
               "3D1 (~3f, theta char.)": "3D1", "D6 (~2f+t)": "D6"}
    sections = {}
    for r in secs["results"]:
        lower[(r["curve"], name_of[r["bundle"]])] = r["certified_lower_bound_h0_QQ"]
        sections[(r["curve"], name_of[r["bundle"]])] = r["sections"]
        if name_of[r["bundle"]] == "D6+D11":
            # 4 D1 ~ D6 + D11 on C (toric relations restricted to C); the same sections apply
            lower[(r["curve"], "4D1")] = r["certified_lower_bound_h0_QQ"]
            sections[(r["curve"], "4D1")] = r["sections"]

    curves = {}
    for c, info in CURVES.items():
        d1, d2 = info["d"]
        g = genus(d1, d2)
        deg = int(fc["chirality"][c]) + g - 1
        entry = {
            "locus_in_B": info["locus"],
            "classes": f"({d1} Kbar) . ({d2} Kbar)",
            "fields": info["field"],
            "arithmetic_genus": g,
            "canonical_degree_2g-2": 2 * g - 2,
            "chirality_chi": int(fc["chirality"][c]),
            "induced_bundle_degree": deg,
            "spin_offset_deg_minus_(g-1)": deg - (g - 1),
            "target_h0_h1": info["target"],
        }
        if (d1, d2) == (1, 1):
            entry["smooth_in_B"] = all(smooth[f"curves_GF{p}"][c]["smooth"] for p in (32003, 1000003))
            entry["K_C"] = "Kbar|_C ~ 3a (a = D6|_C); f = D1|_C ~ D3|_C; D11|_C ~ 2a - 2f; t = a - 2f is 3-torsion and nontrivial"
            entry["induced_bundle_Q_class"] = "(2/3) Kbar|_C = K_C^(1/2) + (1/6) Kbar|_C (degree 9 + 3)"
            entry["toric_degree12_classes"] = "exactly three: 4f, 4f + t, 4f + 2t (toric Pic image = Z f + Z/3 t)"
            table = {}
            for nm in ["O", "D6-2D1", "D11-D6", "2D1-D6", "3D6-Kbar", "2D6", "2D11", "D6+D11", "4D1", "3D1", "D6"]:
                up = upper[(c, nm)]
                h0u = max(v[0] for v in up.values())
                lo = lower.get((c, nm))
                if nm in ("O", "3D6-Kbar"):
                    lo = 1          # the constant section (the class is trivial on C)
                if nm in ("D6-2D1", "D11-D6", "2D1-D6"):
                    lo = 0
                row = {"h0_h1_GF32003": up["32003"], "h0_h1_GF1000003": up["1000003"],
                       "h0_upper_bound_QQ": h0u, "h0_lower_bound_QQ": lo,
                       "two_sided": lo == h0u, "h0_QQ": h0u if lo == h0u else None,
                       "h1_QQ": (h0u - (up["32003"][0] - up["32003"][1])) if lo == h0u else None}
                if (c, nm) in sections:
                    row["explicit_sections"] = sections[(c, nm)]
                table[nm] = row
            entry["toric_line_bundles"] = table
            entry["toric_cube_roots_of_2K_C"] = {
                "4f+2t = 2D6": table["2D6"]["h0_QQ"], "4f+t = 2D11": table["2D11"]["h0_QQ"],
                "4f = D6+D11": table["D6+D11"]["h0_QQ"]}
            entry["status"] = ("CERTIFIED NEGATIVE for toric roots: every toric degree-12 bundle has h0 >= 4 "
                               "(exact h0 = 4, 4, 6); the actual flux-induced root (one of the non-toric cube roots) "
                               "is not determined -> target (3,0) OPEN")
        else:
            s = sing["GF32003"][c]
            entry["smooth_in_B"] = False
            entry["singularities"] = {"nodes": s["nodes"], "at": s["yukawa_locus"],
                                      "structural_reason": "P_H in (s1,s5)^2" if c == "(1,2)_-1/2" else "P_R in (s5,s6)^2",
                                      "ordinary_nodes_certified_GF32003_GF1000003": s["all_singularities_ordinary_nodes_at_yukawa"]
                                      and sing["GF1000003"][c]["all_singularities_ordinary_nodes_at_yukawa"]}
            entry["geometric_genus_normalization"] = s["geometric_genus_normalization"]
            entry["K_C"] = "K_C = 3 Kbar|_C (adjunction, degree 162)"
            entry["relations_on_normalization"] = (
                "div(s5) = Y1 + Y4~, div(s1) = Z12 + Y4~, div(s9) = Y1 + Y2, so Kbar ~ Y1 + Y4~ ~ Y1 + Y2 ~ Z12 + Y4~ "
                "(Y4~ = the 36 preimages of the 18 nodes, Z12 = V(s1,s2,s3); degrees 18, 36, 36, 18)"
                if c == "(1,2)_-1/2" else
                "div(s5) = Y6 + Y5~, div(s6) = Y3 + Y5~, div(s3) = Y3 + Y2, so Kbar ~ Y6 + Y5~ ~ Y3 + Y5~ ~ Y2 + Y3 "
                "(Y5~ = the 36 preimages of the 18 nodes; degrees 18, 36, 18, 36)")
            entry["representative_of_degree_84_in_span_of_toric_and_full_yukawa_loci"] = {
                "exists": False,
                "reason": (f"toric restrictions have degrees in {lat['gcd_genus82_toric']}Z and full Yukawa loci (and node "
                           "preimage sets) degrees in 18Z, while 84 = 9*9 + 3; individual Yukawa points are not used"),
            }
            entry["status"] = ("OPEN: the induced bundle is necessarily a non-toric root (order divisible by 3); "
                               "h0 not computed. Curve in B is nodal (18 nodes), so 'smooth matter curve' means the "
                               "normalization (genus 64) or the curve in Y4; which one carries the zero modes is not settled here")
        curves[c] = entry

    yuk = []
    for y in YUKAWA:
        key = y["name"] if y["name"] != "Y5" else "Y5_reduced_V(s5,s6,s9)"
        row = dict(y)
        for fld in ("GF32003", "GF1000003", "QQ"):
            v = smooth[f"yukawa_{fld}"][key]
            row[f"points_{fld}"] = v["points_with_multiplicity"]
            row[f"transverse_{fld}"] = v["transverse"]
        row["in_torus"] = all(smooth[f"yukawa_boundary_GF{p}"]["boundary_hits"] == 0 for p in (32003, 1000003))
        yuk.append(row)

    stacks = stack_cohomology()
    out = {
        "schema": "wave16_track16a_p39_spectrum_handoff_v1",
        "instance": {"seed": 20261203, "coefficients": "data/instance_coefficients.json",
                     "Y4_smooth_GF32003": smooth["Y4_GF32003"]["smooth"], "Y4_smooth_GF1000003": smooth["Y4_GF1000003"]["smooth"],
                     "Y4_smooth_over_QQ": smooth["Y4_GF32003"]["smooth"] or smooth["Y4_GF1000003"]["smooth"],
                     "certificate": "Groebner basis {1} for (F, dF) on all 126 charts over GF(p); properness over Z_(p) lifts smoothness to QQ"},
        "flux": {"G4": "QSM flux (see p39_geometry_handoff.json)", "chirality": {k: int(v) for k, v in fc["chirality"].items()},
                 "N_D3": int(fc["N_D3"]), "half_G2": str(fc["half_G2"]),
                 "integrality": "necessary conditions pass; G4 + c2/2 not in L_Z (order 3 in the discriminant group); OPEN whether a non-toric integral class completes it"},
        "matter_curves": curves,
        "toric_degree_lattice": lat,
        "light_spectrum": {
            "chiral": "3 x [(3,2)_1/6 + (3b,1)_-2/3 + (3b,1)_1/3 + (1,2)_-1/2 + (1,1)_1]; anomaly free; no chiral exotics (the five curves are the only charged codimension-two loci of F11)",
            "vector_like_matter_curves": "OPEN: depends on the flux-induced roots. Conditional result: if the genus-10 bundles were toric cube roots, each of Q, u^c, e^c would carry >= 1 extra vector-like pair (h0 = 4 or 6)",
            "higgs_pair": "OPEN (target (h0,h1) = (4,1) on the nodal genus-82 curve)",
            "bulk_adjoints": {
                "SU3_on_V(s9)": {"h^{1,0}(S)": 0, "h^{2,0}(S)": 1, "adjoint_chirals_(8,1)_0": 1},
                "SU2_on_V(s3)": {"h^{1,0}(S)": 0, "h^{2,0}(S)": 1, "adjoint_chirals_(1,3)_0": 1},
                "flux_on_stack_Cartans": "G4.D.D_a = 0 for all D and Cartan D_a: no flux twist of the adjoint count",
                "stack_cohomology": stacks,
                "status": "MAJOR: one massless adjoint chiral per non-abelian stack at the zero-mode level (K3 stacks); lifting by the flux superpotential is not computed",
            },
            "D3_7_states": {"N_D3": int(fc["N_D3"]),
                            "status": "OPEN/conditional: D3 positions are moduli; D3-7 strings are massive when the D3-branes sit away from V(s3) and V(s9); not stabilized here"},
        },
        "yukawa": {
            "points": yuk,
            "evaluation_map": "Y^R_{ij} = sum_{p in Yk} psi_i(p) chi_j(p) phi(p) with psi, chi, phi holomorphic zero modes (sections of the induced bundles) evaluated at the transverse Yukawa points; equivalently Tr_{A/Q}(h psi_i chi_j) on A = Q[t]/I_Yk",
            "generically_nonzero": {"up": True, "down": True, "lepton": True,
                                    "basis": "the three couplings are realised geometrically at transverse codimension-three points (18, 36, 18 points) inside the torus"},
            "rank3_up": "OPEN (no Higgs zero-mode section; induced roots on Q and u^c curves unknown)",
            "rank3_down": "OPEN",
            "rank3_lepton": "OPEN",
            "dimension4_operators": "Q d^c L (Y2), L L e^c (Y4) and u^c d^c d^c (Y5) are geometrically allowed",
        },
    }
    return out


def write():
    data = build()
    (HERE / "p39_spectrum_handoff.json").write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")
    return data


if __name__ == "__main__":
    d = write()
    for c, e in d["matter_curves"].items():
        print(c, e["arithmetic_genus"], e["induced_bundle_degree"], e.get("toric_cube_roots_of_2K_C"), e["status"][:60])
    print(d["toric_degree_lattice"])
