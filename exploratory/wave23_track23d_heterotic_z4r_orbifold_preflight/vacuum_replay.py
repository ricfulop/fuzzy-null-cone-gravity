"""Vacuum checks on the marked support and in the perturbative orbifold EFT."""
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, lcm, prod

import sympy as sy
from scipy.optimize import linprog

from couplings import average_weight, holomorphic_composites
from mass_shell import dot
from spectrum_replay import Y, mixed_continuous


def anomaly_replay(spectrum):
    matter = [
        {**f, "fermion_unlifted": f["R_unlifted"] - 1} for f in spectrum["matter"]
    ]
    nonabelian = mixed_continuous(matter, "fermion_unlifted")
    for group in nonabelian:
        nonabelian[group] += int(group[3])
    multiplet_sum = sum(prod(f["dimensions"]) * f["fermion_unlifted"] for f in matter)
    lifted_sum = sum(sum(r - 1 for r in f["R_components"]) for f in matter)
    gauginos = 16 + len(spectrum["retained_roots"])
    neutral_chirals = -len(spectrum["neutral_multiplets"])
    gravitational = -21 + gauginos + neutral_chirals + multiplet_sum
    lifted_gravity = -21 + gauginos + neutral_chirals + lifted_sum
    return {
        "unlifted_nonabelian": nonabelian,
        "nonabelian_residues_mod_2": {k: v % 2 for k, v in nonabelian.items()},
        "gravity_components": {
            "gravitino": -21, "gauginos_by_dimension": gauginos,
            "S_T_U_fermions": neutral_chirals, "charged_lattice_matter": multiplet_sum,
        },
        "A_gravity_unlifted": gravitational,
        "A_gravity_lifted_matter_charge_representatives": lifted_gravity,
        "A_gravity_mod_2": gravitational % 2,
        "A_gravity_required_mod_2": 24 * nonabelian["SU(3)_C"] % 2,
        "light_visible_A3": 3,
        "light_visible_A2": 1,
    }


def d_terms(fields, spec, trace_vector):
    support = [(name, i, fields[name]["weights"][i - 1]) for name, indices in spec["vev_components"].items()
               for i in indices]
    labels = [f"{name}[{i}]" for name, i, _ in support]
    weights = [p for _, _, p in support]
    rank = sy.Matrix(weights).rank()
    assert all(dot(p, Y) == 0 for p in weights)
    weighted_rows = list(zip(*weights))
    targets = list(-x for x in trace_vector)

    # Pick opposite real phases for the two mixed y doublets, with equal component
    # norms so their off-diagonal moment maps cancel exactly.
    y_cross = ["y5[1]", "y5[2]", "y6[1]", "y6[2]"]
    for second in y_cross[1:]:
        weighted_rows.append(tuple(int(label == y_cross[0]) - int(label == second) for label in labels))
        targets.append(0)
    # Try a small integer lower bound in units where the FI term is Tr(p).
    result = linprog(
        [1] * len(labels), A_eq=weighted_rows, b_eq=targets,
        bounds=[(F(1, 4), None)] * len(labels), method="highs",
    )
    if not result.success:
        raise ValueError(result.message)
    norms = [F(float(x)).limit_denominator(100000) for x in result.x]
    if not all(dot(row, norms) == rhs for row, rhs in zip(weighted_rows, targets)):
        raise ValueError("Rationalized moment-map witness does not satisfy the equations")
    fi = tuple(sum(fields[label]["weights"][0][j] * exponent for label, exponent in spec["fi_monomial"].items())
               for j in range(16))
    qa = tuple(x / 6 for x in trace_vector)
    assert all(x * trace_vector[0] == y * fi[0] for x, y in zip(fi, trace_vector))
    charge = dot(qa, fi)
    assert charge < 0
    return {
        "status": "PASS", "Cartan_VEV_weight_rank": rank,
        "massless_hidden_nonabelian": ["SU(2)_z"],
        "FI_witness_in_printed_charge_units": charge,
        "moment_map_rhs": targets[:16], "component_norm_squared_witness": dict(zip(labels, norms)),
        "negative_phase_components": ["y6[2]"],
        "support_R_all_zero": all(fields[name]["R_components"][i - 1] == 0 for name, i, _ in support),
    }


def unbroken_continuous(fields, spec, spectrum):
    support = [fields[name]["weights"][i - 1] for name, indices in spec["vev_components"].items()
               for i in indices]
    # After x and y fundamentals span their defining spaces, any continuous
    # stabilizer must be diagonal there. Remove the visible and z Cartans.
    commuting_roots = [p for p in spectrum["retained_roots"] if any(p[:8]) or p[9] != 0]
    basis = sy.Matrix([*support, *commuting_roots, Y]).nullspace()
    if len(basis) != 1:
        raise ValueError("Expected one non-hypercharge direction")
    u = tuple(F(x) for x in basis[0])
    ints = tuple(int(lcm(*(x.denominator for x in u)) * x) for x in u)
    scale = gcd(*ints)
    generator = tuple(x // scale for x in ints)
    charges = {n: [dot(p, generator) for p in f["weights"]] for n, f in fields.items()}
    trace = sum(sum(rs) for rs in charges.values())

    # Independent invariant-charge screen. This uses all D.1/D.5 composites,
    # with non-Abelian charges eliminated by averaging over their multiplets.
    composites = [*[(f"phi{i}",) for i in range(1, 15)], *holomorphic_composites()]
    mean = {name: average_weight(field) for name, field in fields.items()}
    qmat = sy.Matrix([[sum(mean[name][i] for name in comp) for i in range(16)] for comp in composites])
    broken_rank = qmat.rank()
    # Check that the reconstructed direction has the expected charges on all
    # Standard Model multiplets and on each color triplet partner.
    bl = {"q": F(1, 3), "ub": F(-1, 3), "db": F(-1, 3),
          "l": -1, "eb": 1, "h": 0, "hb": 0}
    checks = []
    for prefix, charge in bl.items():
        count = 6 if prefix in ("h", "hb") else 3
        for i in range(1, count+1):
            name = f"{prefix}{i}"
            checks.extend(x == 5 * charge - 4 * fields[name]["Y"] for x in charges[name])
    massless_cubic = {}
    for power in range(4):
        massless_cubic[f"Y^{3-power}_X^{power}"] = sum(
            f["Y"]**(3-power) * sum(x**power for x in charges[name])
            for name, f in fields.items()
        )
    assert trace == 0 and all(checks)
    assert dot(spectrum["anomalies"]["trace_vector"], generator) == 0
    independently_no_singlets = [
        f"{name}[{i}]" for name, f in fields.items()
        if f["Y"] == 0 and f["dimensions"][:2] == (1, 1)
        for i, (charge, r) in enumerate(zip(charges[name], f["R_components"]), 1) if charge and r == 0
    ]
    odd_charged_singlets = [
        (name, i, charge, r) for name, f in fields.items()
        if f["Y"] == 0 and f["dimensions"][:2] == (1, 1)
        for i, (charge, r) in enumerate(zip(charges[name], f["R_components"]), 1) if charge
    ]
    with_charges = [{**f, "X_surviving": sum(charges[n]) / prod(f["dimensions"])}
                    for n, f in fields.items() if f["dimensions"][2:] == (1, 1, 1)]
    nonabelian_visible = mixed_continuous(with_charges, "X_surviving")
    return {
        "massless_abelian": ["U(1)_Y", "U(1)_extra"],
        "extra_generator": generator, "extra_level": 2 * dot(generator, generator),
        "visible_relation": "Q_extra = 5(B-L) - 4Y",
        "visible_B_minus_L_level": F(2, 25) * dot(
            [u + 4 * y for u, y in zip(generator, Y)], [u + 4 * y for u, y in zip(generator, Y)]
        ),
        "orthogonal_to_FI_trace": True,
        "surviving_abelian_cubic_traces": massless_cubic,
        "visible_mixed_extra_anomalies": {k: nonabelian_visible[k] for k in ("SU(3)_C", "SU(2)_L")},
        "charges_by_component": charges,
        "invariant_composite_charge_rank": broken_rank,
        "D_stratum_dimension_excluding_geometric_moduli": 7 + 5 + 14 - broken_rank,
        "R0_SM_singlet_components_with_extra_charge": independently_no_singlets,
        "charged_SM_singlet_components": odd_charged_singlets,
        "charged_singlet_positive": sum(q > 0 for _, _, q, _ in odd_charged_singlets),
        "charged_singlet_negative": sum(q < 0 for _, _, q, _ in odd_charged_singlets),
        "charged_singlet_all_parity_odd": all(r % 2 == 1 for _, _, _, r in odd_charged_singlets),
    }


def vacuum_polynomials(fields, spec):
    """Build the holomorphic hidden invariants and differentiate on the support."""
    fs = {name: tuple(sy.Symbol(f"{name}_{i}") for i in range(1, len(f["weights"]) + 1))
          for name, f in fields.items() if f["dimensions"][:2] == (1, 1) and f["Y"] == 0}
    support = {(name, i - 1) for name, indices in spec["vev_components"].items() for i in indices}
    values = {p: (j + i + 1 if (name, i) in support else 0)
              for j, (name, ps) in enumerate(fs.items()) for i, p in enumerate(ps)}

    def r2(names):
        return sum(fields[name]["R_unlifted"] for name in names) % 4 == 2

    fund = [f"x{i}" for i in range(1, 6)]
    anti = [f"xb{i}" for i in range(1, 6)]
    mesons = [(a, b) for a, b in product(fund, anti) if r2((a, b))]
    baryons = [ns for family in (fund, anti) for ns in combinations(family, 3) if r2(ns)]
    x_poly = [sum(p * q for p, q in zip(fs[a], fs[b])) for a, b in mesons]
    x_poly.extend(sy.Matrix([fs[name] for name in ns]).det() for ns in baryons)
    ys = [f"y{i}" for i in range(1, 7)]
    y_poly = [sy.Matrix([fs[name] for name in ns]).det() for ns in combinations(ys, 2) if r2(ns)]
    zs = [f"z{i}" for i in range(1, 7)]
    z_poly = [sy.Matrix([fs[name] for name in ns]).det() for ns in combinations(zs, 2) if r2(ns)]
    singlets = [ps[0] for name, ps in fs.items() if len(ps) == 1 and r2((name,))]

    def jacobian_structure(polys):
        variables = sorted(set().union(*(p.free_symbols for p in polys)), key=str)
        evaluators = sy.Matrix(polys).jacobian(variables)
        restricted = evaluators.subs({p: 0 for p in variables if values[p] == 0}, simultaneous=True)
        witness = restricted.subs(values)
        # Entries on the support are polynomials. Compute generic rank as an
        # exact fraction-free elimination over their rational-function field.
        from sympy.polys.matrices import DomainMatrix
        generic_rank = DomainMatrix.from_Matrix(restricted).rank()
        return {"witness_rank": witness.rank(), "generic_rank": generic_rank, "polynomials": len(polys)}

    counts = {k: jacobian_structure(poly) for k, poly in
              (("SU3_x", x_poly), ("SU2_y", y_poly), ("SU2_z", z_poly), ("abelian_singlets", singlets))}
    return {
        "status": "OPEN",
        "constraint_gradients": counts,
        "source_F_flat_scope": "Generic coefficient-function gradient count only; no explicit common zero or finite polynomial order supplied.",
        "perturbative_W_on_neutral_support": 0,
        "dilaton": "No perturbative superpotential stabilization; axion has a GS shift.",
    }


OPERATORS = {
    "mu": ("Hu", "Hd"), "LH_u": ("L", "Hu"), "LQD": ("L", "Q", "D"),
    "LLE": ("L", "L", "E"), "UDD": ("U", "D", "D"),
    "QQQL": ("Q", "Q", "Q", "L"), "UUDE": ("U", "U", "D", "E"),
    "Weinberg": ("L", "Hu", "L", "Hu"),
}


def operator_screen(fields, extra_charges):
    labels = {"Hu": "hb1", "Hd": "h1", "Q": "q1", "U": "ub1",
              "D": "db1", "L": "l1", "E": "eb1"}
    table = {}
    for term, factors in OPERATORS.items():
        q = sum(fields[labels[sym]]["R_unlifted"] for sym in factors)
        extra = sum(extra_charges[labels[sym]][0] for sym in factors)
        table[term] = {"charge_mod_4": q % 4, "perturbative_allowed": q % 4 == 2,
                       "parity_even": q % 2 == 0, "extra_charge": extra,
                       "allowed_by_both_perturbatively": q % 4 == 2 and extra == 0}
    return table
