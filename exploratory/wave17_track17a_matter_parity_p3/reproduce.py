"""Regenerate exact handoffs and the arithmetic certificate."""
from itertools import combinations
import json
from math import lcm, prod
from pathlib import Path

from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_decomp

from geometry import (BASE, BASIS, CONES, DEGREES, GRAPH, L9, L10, M, MONOMIALS, NAMES,
                      PLANE, RAYS, cox_degrees, section_terms, stanley_reisner)
from hodge import numbers
from intersections import (Q, QCLASS, PCLASS, YCLASS, add, ambient, chern, chow_top,
                           divisor, flux_data, integrate, lattice, lin, monomial, mul,
                           on_y, scale)

HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE/name).read_text())


def write(name, value):
    (HERE/name).write_text(json.dumps(value, indent=2, allow_nan=False)+"\n")


def integral_rows(m):
    assert all(v.q == 1 for v in m)
    return [list(map(int, row)) for row in m.tolist()]


def polynomial(p):
    return {"*".join(m): str(c) for m, c in sorted(p.items())}


def spectrum(surfaces, g, hyper, kk):
    h = divisor("a")
    indices = {name: integrate(mul(s, g), on_y) for name, s in surfaces.items()}
    assert all(i.denominator == 1 for i in indices.values())
    fields = {
        "21": ("L", "W2 ∩ g21", 22),
        "22": ("Hu/Hd", "W2 ∩ g22", 28),
        "31": ("uc", "W3 ∩ d1", 3),
        "32": ("even triplet", "W3 ∩ g32", 6),
        "33": ("dc", "W3 ∩ g33", 11),
        "34": ("even triplet", "W3 ∩ g34", 9),
        "Q": ("Q", "W2 ∩ W3", 2),
        "11": ("Ec", "I(1,−)", 49),
        "12": ("even singlet", "I(1,+)", 59),
    }
    curves = {}
    for name, (field, locus, degree) in fields.items():
        s = surfaces[name]
        y = integrate(mul(s, h, hyper), on_y)/degree
        discrete = 3*integrate(mul(s, h, kk), on_y)/degree
        assert discrete.denominator == 1
        curves[name] = {"field": field, "base_locus": locus, "base_degree": degree,
                        "index_eq_3_20": int(indices[name]), "surface_hypercharge": str(y),
                        "parity_mod_2": int(discrete) % 2}
    curves["13"] = {"field": "neutral odd singlet", "base_locus": "I(0,−)",
                    "base_degree": None, "index_eq_3_20": 0,
                    "surface_hypercharge": "0", "parity_mod_2": 1}
    operators = {"LQD": ("21", "Q", "33"), "LLE": ("21", "21", "11"),
                 "UDD": ("31", "33", "33")}
    k, w2, w3, s7, s9 = 4, 2, 1, 5, 2
    y1 = w2*(6*k*k-4*k*s7+2*s7*s7+4*k*s9-2*s9*s9-2*k*w2-2*s9*w2
             -k*w3-3*s7*w3-s9*w3+w2*w3+2*w3*w3)
    return {"status": "unquantized vertical flux; physical spectrum deferred",
            "curves": curves, "gauge_stack_h0q": {"SU2": [1, 0, 0], "SU3": [1, 0, 0]},
            "yukawa": {"up": {"locus": "Y8: W2 ∩ W3 ∩ d1", "degree": w2*w3*fields["31"][2]},
                       "down": {"locus": "Y7: W2 ∩ W3 ∩ g33", "degree": w2*w3*fields["33"][2]},
                       "lepton": {"locus": "Y1: 21 ∩ 22 ∩ I(1,−) enhancement",
                                  "degree_class_from_table_B_1": y1}},
            "operator_parities_mod_2":
                {k: sum(curves[n]["parity_mod_2"] for n in v) % 2 for k, v in operators.items()},
            "physical_root": None, "higgs_cohomology": None}


def handoffs():
    surfaces, hyper, kk, ansatz, g = flux_data()
    source_coeffs = ("1/12", "7/24", "-1/48", "-5/6", "1/48", "5/24")
    products, gram, hermite, smith, pairings, coords = lattice()
    indices = list(gram.rref()[1])
    gram_basis = gram[indices, indices]
    relations = gram_basis.inv()*gram[indices, :]
    assert relations.T*gram_basis*relations == gram
    diag, left, right = smith_normal_decomp(gram_basis, domain=ZZ)
    diag = list(map(int, diag.diagonal()))
    rank = len(diag)
    assert rank == hermite.cols
    assert all(d > 0 for d in diag)
    assert all(diag[j+1] % diag[j] == 0 for j in range(rank-1))
    assert gram_basis.det() == -prod(diag)
    c2, _, c4 = chern()[2:]
    chi = integrate(c4, on_y)
    gg = integrate(mul(g, g), on_y)
    x = add(g, scale(c2, Q(1, 2)))
    assert all(c.q == 1 for c in pairings(x))
    order = lcm(*(int(c.q) for c in coords(x)))
    h = divisor("a")
    condition_cycles = [mul(h, d) for d in
                        (h, kk, divisor("e1"), divisor("f1"), divisor("f2"), hyper)]
    assert not any(integrate(mul(g, c), on_y) for c in condition_cycles)
    constraint_rank = Matrix.hstack(*(pairings(c) for c in condition_cycles+list(surfaces.values()))).rank()
    assert constraint_rank == rank
    fibre_form = Matrix([[integrate(mul(g, divisor(a), divisor(b)), on_y)
                          for b in BASIS[:-1]] for a in BASIS[:-1]])
    zero_area_curve = Matrix([[0, -1, 0, 0, 0, 1]])
    assert -fibre_form[1, :]/3 == zero_area_curve
    graph_normal = [h, divisor("x"), lin({"y": 1, "f1": 1, "f2": 1})]
    graph = mul(QCLASS, *graph_normal)
    graph_vector = Matrix([integrate(mul(graph, {m: 1}), ambient) for m in products])
    graph_projection = gram_basis.inv()*graph_vector[indices, :]
    graph_self = integrate(mul(graph, add(
        *(mul(a,b) for a,b in combinations(graph_normal,2)),
        mul(PCLASS, add(PCLASS, *(scale(d, -1) for d in graph_normal))))), ambient)
    graph_g = integrate(mul(g, graph), ambient)
    graph_c2 = integrate(mul(c2, graph), ambient)
    graph_x = graph_g + graph_c2/2
    assert graph_g == 0 and graph_x.denominator == 2
    s = spectrum(surfaces, g, hyper, kk)
    g_basis = gram_basis.inv()*pairings(g)[indices, :]
    c2_basis = gram_basis.inv()*pairings(c2)[indices, :]
    assert relations.T*graph_vector[indices, :] == graph_vector
    checks = {str(p): {"chart_count": len(read(f"charts_{p}.json")),
                        "all_unit": all(row["unit"] for row in read(f"charts_{p}.json")),
                        "base_charts": read(f"base_{p}.json")} for p in (32003, 1000003)}
    handoff = {
        "row": [2, 1, 5, 2], "base": "P3", "W2": "w*a+a^2+b*c", "W3": "w",
        "ambient": {"rays": RAYS, "maximal_cones": CONES, "stanley_reisner": stanley_reisner(),
                    "divisor_basis": BASIS, "cox_degrees": cox_degrees(),
                    "Q": "e0*e1 - z*(w*a+a^2+b*c)", "w_pullback": "f0*f1*f2",
                    "P_monomials_z_chart": MONOMIALS, "coefficient_degrees": DEGREES,
                    "coefficient_order": BASE,
                    "coefficients": {i: [[*e,c] for e,c in sorted(p.items())]
                                     for i,p in section_terms().items()}},
        "smoothness": checks, "euler": int(chi), "hodge_11_21_31_22": numbers(int(chi)),
        "c2_ambient_representative": polynomial(c2), "c2_squared": int(integrate(mul(c2,c2),on_y)),
        "divisor_products": products, "gram": integral_rows(gram), "gram_basis_indices": indices,
        "rank": rank, "smith": diag, "discriminant_absolute": prod(diag),
        "flux": {"table_coefficients": source_coeffs, "class": polynomial(g),
                 "hypercharge": polynomial(hyper), "kk_discrete_divisor": polynomial(kk),
                 "G_in_gram_basis": list(map(str, g_basis)), "c2_in_gram_basis": list(map(str, c2_basis)),
                 "constraint_rank": constraint_rank, "G_squared": str(gg),
                 "x_squared": str(integrate(mul(x,x),on_y)), "x_L_order": order,
                 "x_divisor_product_pairings": [int(v) for v in pairings(x)],
                 "primitivity_F_theory_limit": True, "primitivity_resolved_interior": False,
                 "resolved_zero_area_curve": integral_rows(zero_area_curve)[0],
                 "resolved_pairing_form": integral_rows(fibre_form),
                 "N_D3_formal": int(chi/24-gg/2), "chi_over_24": str(chi/24),
                 "quantization": "OBSTRUCTED_ROUTE_B_ON_VERTICAL_LINE",
                 "smallest_integral_vertical_family_number": None},
        "obstruction": {"plane": PLANE, "ell": GRAPH, "m": M, "L9": L9, "L10": L10,
                        "cycle": ["plane", "x", "y*f1*f2-s*ell"],
                        "ambient_pushforward": polynomial(graph), "G_pairing": str(graph_g),
                        "c2_pairing": str(graph_c2), "shifted_pairing": str(graph_x),
                        "self_intersection": int(graph_self),
                        "vertical_projection_square": str((graph_projection.T*gram_basis*graph_projection)[0])},
        "couplings": {"tau_star_anticanonical": int(Q(4,2)), "SU2_over_SU3_tree_inverse": 2,
                      "needed_inverse_threshold_difference_at_tree_SU3_24_to_26": [-26,-24]},
    }
    cert = {"basis_gram": integral_rows(gram_basis), "all_gram": integral_rows(gram),
            "relations": integral_rows(relations), "left": integral_rows(left),
            "right": integral_rows(right), "left_inv": integral_rows(left.inv()),
            "right_inv": integral_rows(right.inv()), "smith_diagonal": diag,
            "G48_in_basis": integral_rows(48*g_basis),
            "c2_in_basis": integral_rows(c2_basis),
            "graph_pairing_in_basis": integral_rows(graph_vector[indices, :].T),
            "conditions_scaled6": integral_rows(Matrix([
                [6*integrate(mul(c,{products[i]:1}),on_y) for i in indices]
                for c in condition_cycles+list(surfaces.values())])),
            "chi": int(chi), "formal_tadpole": int(chi/24-gg/2),
            "chiral_indices": [v["index_eq_3_20"] for k,v in s["curves"].items() if k != "13"]}
    return handoff, s, cert


if __name__ == "__main__":
    for file, values in zip(("p3_geometry_handoff.json", "p3_spectrum_handoff.json",
                             "arithmetic.json"), handoffs(), strict=True):
        write(file, values)
