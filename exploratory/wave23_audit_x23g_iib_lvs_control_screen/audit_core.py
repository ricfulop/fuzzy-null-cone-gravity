"""Core checks of Audit X23G (auditor code; nothing imported or copied from 23G or X23E code).

python3 -I -B audit_core.py [--no-sugra]   writes outputs/audit_core.json

Blocks
  thresholds   leading-order LVS cutoffs, rational-bound grades, Model I control, F2 crossing
  sugra        exact N=1 supergravity minima vs the leading/first-order formula (numerical)
  appendix_a   arXiv:1206.5237 App. A geometry from its GLSM data (exact)
  ks_11_491    arXiv:2204.13115 Sec. 5 geometry: reflections, diagonality, fibration, D7 chirality
  lemma        fibration-lemma controls on the three published phases
  table_23g    23G's tabulated stretch values recomputed from its tabulated chi_hat and kappa
  flux_c1      D3 budgets versus the refined tadpole conjecture (arithmetic only)
Every exact quantity is a Fraction or int; floats appear only in numerical blocks.
"""
import json
import sys
from fractions import Fraction as F
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import mpmath as mp  # noqa: E402

from fibration_screen import screen_polytope  # noqa: E402
from geometries import APPA_1206, KS_11_491, MAIN_1206  # noqa: E402
from orientifold import fixed_loci, h21_split, monomials, o_plane_data  # noqa: E402
from polytope import (facets, fibration_compatible, fine_triangulations, hirzebruch_type,  # noqa: E402
                      lattice_points, planar_coords, two_faces)
from thresholds import (chi_threshold, d_of, stretch_grade, sugra_check, u_cubed_bounds,  # noqa: E402
                        u_leading, xi_of)
from toric import Toric, diagonal_defect  # noqa: E402


def q(x):
    """Serialize an exact rational as an int or 'p/q' string."""
    x = F(x)
    return int(x) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


def fl(x, digits=12):
    return float(mp.nstr(mp.mpf(x), digits))


# ---------------------------------------------------------------------------------------------
def u_common(chi_hat, kappas):
    """Common leading size for equal exponents: 2 (sum_i d_i) u^(3/2) = xi."""
    xi = xi_of(chi_hat)
    if xi <= 0:
        return None
    return (xi / (2 * sum(d_of(k) for k in kappas))) ** (mp.mpf(2) / 3)


def thresholds_block():
    mp.mp.dps = 30
    single = {str(k): fl(chi_threshold(k, 1)) for k in range(1, 10)}
    brackets = {}
    for name, kappa, n, lo, hi in [("dP5_pair", 4, 2, 1100, 1101), ("dP5_single", 4, 1, 550, 551),
                                   ("dP0_single", 9, 1, 366, 367), ("dP8_single", 1, 1, 1100, 1101),
                                   ("dP1_single", 8, 1, 389, 390)]:
        brackets[name] = {"below": lo, "grade_below": stretch_grade(-lo, kappa, n),
                          "above": hi, "grade_above": stretch_grade(-hi, kappa, n)}
    model_i = {"u_corrected": fl(u_leading(-56, 4, 2)), "u_bare": fl(u_leading(-96, 4, 2)),
               "u_enlarged_chi_hat_minus_2000": fl(u_leading(-2000, 4, 2))}
    # F2: curvature chi(S)/24 equals the tree size u at |chi_hat| = T * (chi(S)/48)^(3/2), dP5 chi(S)=8
    crossing = chi_threshold(4, 2) * (mp.mpf(8) / 48) ** mp.mpf(1.5)
    return {"single_hole_threshold_by_kappa": single, "pair_dP5_threshold": fl(chi_threshold(4, 2)),
            "rational_brackets": brackets, "model_I": model_i,
            "F2_dP5_pair_crossing_abs_chi_hat": fl(crossing, 10)}


def sugra_block():
    cases = [
        ("appA_gs0.1_a2pi", -420, 9, mp.mpf("0.1"), 2 * mp.pi, 1, 10),
        ("appA_gs0.1_a2pi_A3_W02", -420, 9, mp.mpf("0.1"), 2 * mp.pi, 3, 2),
        ("appA_gs0.2_a2pi3", -420, 9, mp.mpf("0.2"), 2 * mp.pi / 3, 1, 10),
        ("dP5_single_-560_gs0.1_a2pi", -560, 4, mp.mpf("0.1"), 2 * mp.pi, 1, 10),
    ]
    out = {}
    for name, chi_hat, kappa, gs, a, A, W0 in cases:
        r = sugra_check(chi_hat, kappa, gs, a, A=A, W0=W0)
        out[name] = {
            "u_sugra": fl(r["u_sugra"], 10), "u_leading": fl(r["u_leading"], 10),
            "u_first_order": fl(r["u_first_order"], 10),
            "rel_dev_from_first_order": fl(abs(r["u_sugra"] / r["u_first_order"] - 1), 4),
            "hessian_positive": bool(all(e > 0 for e in r["hessian_eigs_lnTb_tau_s"])),
            "V_negative": bool(r["V_at_min"] < 0),
        }
        mp.mp.dps = 30
    return out


# ---------------------------------------------------------------------------------------------
def appendix_a_block():
    g = APPA_1206
    T = Toric(g["Q"], g["sr"], g["names"])
    n = T.n
    e = [T.unit(i) for i in range(n)]
    Z, W2, W4, W5 = 5, 1, 3, 4
    o7 = [x + y for x, y in zip(e[W2], e[W5])]  # fixed locus W2 W5 - W3 W4 = 0 of (W2,W4)<->(W3,W5)
    chi = T.euler_cy()
    cube_o7 = T.cy_triple(o7, o7, o7)
    chi_o7 = T.divisor_euler(o7)
    chi_hat = chi + 2 * cube_o7
    dZ, _ = diagonal_defect(T, Z, e)
    d4, _ = diagonal_defect(T, W4, e)
    d5, _ = diagonal_defect(T, W5, e)
    n_o3 = g["n_o3_printed"]
    hp, hm = h21_split(4, 214, chi_o7 + n_o3, h11_minus=1)
    lo, hi = u_cubed_bounds(int(chi_hat), 9, 1)
    mp.mp.dps = 30
    cover = {"O7": chi_o7 / 6, "O3": F(n_o3, 2), "SO8_D7_stack": chi_o7 / 3}
    return {
        "chi": q(chi), "hodge": g["hodge"], "chi_from_hodge": 2 * (4 - 214),
        "DZ": {"cube": q(T.cy_triple(e[Z], e[Z], e[Z])), "euler": q(T.divisor_euler(e[Z])),
               "diagonal_defect": q(dZ)},
        "dP8_W4": {"cube": q(T.cy_triple(e[W4], e[W4], e[W4])), "euler": q(T.divisor_euler(e[W4])),
                   "diagonal_defect": q(d4)},
        "dP8_W5": {"cube": q(T.cy_triple(e[W5], e[W5], e[W5])), "euler": q(T.divisor_euler(e[W5])),
                   "diagonal_defect": q(d5)},
        "o7_class_toric": "D_W2 + D_W5",
        "o7_cube": q(cube_o7), "o7_euler": q(chi_o7),
        "o7_o7_Z": q(T.cy_triple(o7, o7, e[Z])), "o7_Z_Z": q(T.cy_triple(o7, e[Z], e[Z])),
        "chi_hat": q(chi_hat),
        "u_leading": fl(u_leading(int(chi_hat), 9, 1), 10),
        "u_cubed_rational_bounds_float": [float(lo), float(hi)],
        "stretch_grade": stretch_grade(int(chi_hat), 9, 1),
        "n_o3_source": n_o3, "h21_plus": q(hp), "h21_minus": q(hm),
        "n_stab_cs_plus_dilaton": q(hm + 1),
        "d3_cover_charge": {k: q(v) for k, v in cover.items()},
        "d3_cover_total_before_flux": q(sum(cover.values())),
        "printed_eq102_total": -19,
    }


# ---------------------------------------------------------------------------------------------
def _ks_toric():
    g = KS_11_491
    return Toric(g["Q"], g["sr"], g["names"]), g


def ks_11_491_block():
    T, g = _ks_toric()
    n = T.n
    e = [T.unit(i) for i in range(n)]
    chi = T.euler_cy()
    c2 = [T.c2_dot(i) for i in range(n)]
    cubes = [T.cy_triple(e[i], e[i], e[i]) for i in range(n)]
    mons = monomials(g["Q"], g["degree"])
    refl = []
    for k in range(n):
        loci, trivial, ninv = fixed_loci(T, g["Q"], mons, k)
        d = o_plane_data(T, loci)
        hp, hm = h21_split(11, 491, d["chi_o7"] + d["n_o3"])
        refl.append({
            "coordinate": g["names"][k],
            "o7_components": [[g["names"][i] for i in x["S"]] for x in d["o7"]],
            "o7_euler_total": q(d["chi_o7"]), "o7_cube_total": q(d["cube_o7"]),
            "n_o3": q(d["n_o3"]), "o5_loci": len(d["o5"]),
            "abs_Q_cover": q(d["q_op_cover"]), "chi_hat": q(chi + 2 * d["cube_o7"]),
            "h21_plus": q(hp), "h21_minus": q(hm),
        })
    diag = []
    for s in range(n):
        worst, wit = diagonal_defect(T, s, e)
        kssi_pos = [g["names"][i] for i in range(n) if i != s and T.cy_triple(e[s], e[s], e[i]) > 0]
        hz = hirzebruch_type(T, s)[0] if s >= 5 else None
        diag.append({"divisor": g["names"][s], "cube": q(cubes[s]), "c2": q(c2[s]),
                     "euler": q(cubes[s] + c2[s]), "max_abs_defect": q(abs(worst)),
                     "witness": [g["names"][wit[0]], g["names"][wit[1]]] if wit else None,
                     "kappa_ssi_positive": kssi_pos, "hirzebruch_n_heuristic": hz})
    # fibration over the toric base (paper's phase) and 2-face triangulation uniqueness
    rays = [tuple(r) for r in T.rays]
    mverts = [tuple(int(F(-x, c)) for x in nn) for (nn, c) in facets([list(r) for r in rays])]
    scr = screen_polytope(mverts, detail=True)
    fibs = []
    for fib in scr["fibrations"]:
        bad, _ = fibration_compatible(T, fib["proj_rows"], fib["base_rays"])
        # a toric divisor is contracted to a point of the base iff its ray projects strictly
        # inside a 2-cone of the base fan; count such rays (0 means no toric 2-dim fibre)
        interior = 0
        for r in rays:
            im = tuple(sum(p[k] * r[k] for k in range(4)) for p in fib["proj_rows"])
            if im != (0, 0) and not any(b[0] * im[1] - b[1] * im[0] == 0 and
                                        b[0] * im[0] + b[1] * im[1] > 0 for b in fib["base_rays"]):
                interior += 1
        fibs.append({"rho_base": fib["rho_base"], "base_rays": [list(b) for b in fib["base_rays"]],
                     "incompatible_cones": len(bad), "cones": len(T.cones),
                     "rays_into_2cone_interior": interior})
    pts = lattice_points(rays)
    faces = two_faces(pts)
    tri = [fine_triangulations(planar_coords([pts[i] for i in f])) for f in faces]
    # D7 chirality: kernel of E -> kappa(D1, E, .) on H^{1,1}
    M = [[T.cy_triple(e[0], e[a], e[b]) for b in range(n)] for a in range(n)]
    rank = _rank(M)
    same_class = [row[0] for row in g["Q"]] == [row[1] for row in g["Q"]]
    lo = refl[0]
    budget_so8 = sum(F(chi_c, 6) + F(chi_c, 3) for chi_c in (24, 24))
    d1 = e[0]
    chi_4d = T.cy_triple([4 * x for x in d1], [4 * x for x in d1], [4 * x for x in d1]) + \
        T.c2_dot_class([4 * x for x in d1])
    budget_whitney = 2 * (F(24, 6) + chi_4d / 12 + 9 * cubes[0])
    return {
        "chi": q(chi), "c2_matches_printed": [int(x) for x in c2] == g["c2_printed"],
        # the KS service lists exactly one polytope for (11,491), with M:680 and N:26 points
        "n_points_dual_polytope": len(pts), "n_points_polytope": len(mons),
        "c2_dot_divisors": [q(x) for x in c2],
        "cubes": [q(x) for x in cubes], "n_monomials": len(mons),
        "reflections": refl,
        "low_charge": {"coordinate": lo["coordinate"], "abs_Q_cover": lo["abs_Q_cover"],
                       "chi_hat": lo["chi_hat"], "h21_minus": lo["h21_minus"],
                       "o7_components": lo["o7_components"]},
        "bound_23G": {"chi_o7_max": 48, "sum_c2_min": -40, "sum_cube_max": 88,
                      "chi_hat_max": -960 + 2 * 88},
        "diagonality": diag,
        "any_diagonal_divisor": any(x["max_abs_defect"] == 0 and F(x["cube"]) > 0 for x in diag),
        "fibrations": fibs, "two_faces": len(faces), "fine_triangulations_per_2face": tri,
        "fibre_form_rank_on_H11": rank, "D1_D2_same_class": same_class,
        "d3_cover_budget_SO8": q(budget_so8), "d3_cover_budget_whitney": q(budget_whitney),
        "n_stab_cs_plus_dilaton": q(F(lo["h21_minus"]) + 1),
    }


def _rank(M):
    A = [[F(x) for x in row] for row in M]
    r = 0
    for c in range(len(A[0])):
        p = next((i for i in range(r, len(A)) if A[i][c] != 0), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        for i in range(len(A)):
            if i != r and A[i][c] != 0:
                f = A[i][c] / A[r][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[r])]
        r += 1
    return r


# ---------------------------------------------------------------------------------------------
def lemma_block():
    out = {}
    for name, g in [("appendix_A", APPA_1206), ("main_1206", MAIN_1206), ("ks_11_491", KS_11_491)]:
        T = Toric(g["Q"], g["sr"], g["names"])
        rays = [tuple(r) for r in T.rays]
        mverts = [tuple(int(F(-x, c)) for x in nn) for (nn, c) in facets([list(r) for r in rays])]
        scr = screen_polytope(mverts, detail=True)
        e = [T.unit(i) for i in range(T.n)]
        diag = [g["names"][s] for s in range(T.n)
                if T.cy_triple(e[s], e[s], e[s]) > 0 and diagonal_defect(T, s, e)[0] == 0]
        out[name] = {
            "fibrations": [{"rho_base": f["rho_base"],
                            "incompatible_cones": len(fibration_compatible(T, f["proj_rows"],
                                                                           f["base_rays"])[0]),
                            "cones": len(T.cones)} for f in scr["fibrations"]],
            "diagonal_divisors_with_positive_cube": diag,
        }
    return out


# 23G screen.json rows at 54ba6d46c072718499b59d290d5a49b850dca0e8 (chi_hat, kappa list, 23G u);
# copied as data with provenance, recomputed below with this file's formula.
TABLE_23G = [
    ("Model I", "2106.11964", -56, [4, 4], 0.2746290510384301),
    ("dP6 main, E3", "1312.0014", -132, [3], 0.7015266338938317),
    ("dP0 trinification", "1206.5237", -144, [9], 1.072202847094254),
    ("dP8 exchange App. A", "1206.5237", -420, [9], 2.188776858243573),
    ("Orientifolded dP0 SU5", "1706.06128", -24, [1, 1], 0.09834266103230324),
    ("D7 SU5", "1110.3333", -28, [2], 0.21797322225971616),
    ("Chiral fibre main", "1709.01518", -28, [2], 0.21797322225971616),
    ("Chiral fibre appendix", "1709.01518", -192, [2], 0.7867412882584258),
    ("Chiral fibre anti-D3", "2412.08723", -192, [2], 0.7867412882584258),
    ("Anti-D3 h11=2 reference", "2010.15903", -224, [9], 1.439463444217443),
    ("P11169 high-tadpole", "1208.3208", -36, [9], 0.42550398185017935),
    ("Racetrack I/II", "1509.06918", -30, [1, 2], 0.12682206967022255),
    ("T-brane M2,36 I2/I3/I4 (catalogue max)", "2609.35985", -260, [2], 0.9629713258199746),
]


def table_block():
    mp.mp.dps = 30
    rows = []
    for name, ax, chi_hat, kap, u23 in TABLE_23G:
        u = u_common(chi_hat, kap)
        rows.append({"row": name, "arxiv": ax, "chi_hat": chi_hat, "kappa": kap,
                     "u_auditor": fl(u, 10), "u_23G": u23,
                     "agree_1e-9": bool(abs(u - mp.mpf(u23)) < mp.mpf("1e-9"))})
    return {"rows": rows, "all_agree": all(r["agree_1e-9"] for r in rows),
            "pass_rows": [r["row"] for r in rows if r["u_auditor"] >= 2]}


def flux_block(appa, ks):
    """Refined tadpole conjecture (2010.10519; covering convention of 2407.16758 App. A):
    stabilizing n moduli at a generic point needs N_flux(cover) > (2/3) n.  The largest ratio
    reported anywhere is n/N = 3.4 (2407.16758, non-geometric LG at the Fermat point)."""
    out = {}
    for name, n_stab, budget in [("appendix_A", F(appa["n_stab_cs_plus_dilaton"]),
                                  F(appa["d3_cover_total_before_flux"])),
                                 ("ks_11_491_low_charge", F(ks["n_stab_cs_plus_dilaton"]),
                                  F(ks["d3_cover_budget_SO8"]))]:
        need = F(2, 3) * n_stab
        need_lg = n_stab / F(34, 10)
        out[name] = {"n_stab": q(n_stab), "cover_budget": q(budget),
                     "refined_need_gt": q(need), "shortfall_factor_refined": q(need / budget),
                     "lg_ratio_need_gt": q(need_lg), "shortfall_factor_lg": q(need_lg / budget)}
    return out


def clean(obj):
    """Recursively serialize Fractions exactly (ints or 'p/q' strings)."""
    if isinstance(obj, dict):
        return {k: clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean(v) for v in obj]
    if isinstance(obj, F):
        return q(obj)
    return obj


def compute(include_sugra=True):
    appa = appendix_a_block()
    ks = ks_11_491_block()
    out = {
        "thresholds": thresholds_block(),
        "appendix_a": appa,
        "ks_11_491": ks,
        "lemma_controls": lemma_block(),
        "table_23g": table_block(),
        "flux_c1": flux_block(appa, ks),
    }
    if include_sugra:
        out["sugra"] = sugra_block()
    return clean(out)


def main():
    res = compute(include_sugra="--no-sugra" not in sys.argv)
    (HERE / "outputs").mkdir(exist_ok=True)
    (HERE / "outputs" / "audit_core.json").write_text(
        json.dumps(res, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps({"appA_chi_hat": res["appendix_a"]["chi_hat"],
                      "ks_low_charge": res["ks_11_491"]["low_charge"],
                      "any_diagonal": res["ks_11_491"]["any_diagonal_divisor"]}, sort_keys=True))


if __name__ == "__main__":
    main()
