"""Source-backed dP0 and PFV control replays, without a flux scan."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import exp, log, pi, sqrt

from geometry import (adjugate_columns, cone_wall_data, contraction, det, dot, lattice_invariants,
                      restriction, triple_intersections)


def period_monodromy(cubic, c2, basis):
    """Check five generating LCS shifts in the published integral frame."""
    size = len(basis) + 1
    checks = []
    for k, ray in enumerate(basis, 1):
        matrix = [[int(i == j) for j in range(2*size)] for i in range(2*size)]
        matrix[k][0] = 1
        matrix[size][0] = Fraction(c2[k-1], 12) + Fraction(cubic(ray, ray, ray), 6)
        matrix[size][size+k] = -1
        for j, a in enumerate(basis, 1):
            a_ak = symmetric_shift(cubic, a, ray)
            matrix[size+j][0] = a_ak - Fraction(cubic(a, ray, ray), 2)
            matrix[size][j] = a_ak + Fraction(cubic(ray, ray, a), 2)
            for l, b in enumerate(basis, 1):
                matrix[size+j][l] = -cubic(a, b, ray)
        columns = list(zip(*matrix))
        symplectic = all(
            dot(a[:size], b[size:]) - dot(a[size:], b[:size])
            == (int(j == i+size) - int(i == j+size))
            for i, a in enumerate(columns) for j, b in enumerate(columns)
        )
        checks.append(symplectic and all(Fraction(v).denominator == 1 for col in columns for v in col))
    return checks


def symmetric_shift(cubic, a, b):
    low, high = sorted((a, b))
    return Fraction(cubic(low, high, high), 2)


def mirror_class_support(points, cones, active, coefficients):
    all_gaps = []
    for cone in cones:
        rays = [points[i] for i in cone]
        determinant_rays = det(rays)
        covector = [sum(coefficients[i]*cofactor[j]
                        for i, cofactor in zip(cone, adjugate_columns(rays))) / determinant_rays
                    for j in range(4)]
        all_gaps.extend((coefficients[i] - dot(covector, points[i]), cone, i)
                        for i in active if i not in cone)
    return all_gaps


def mirror_p_cert(points, dual, original_cones, supports, active, coefficients):
    """Seek an ample lift through retriangulations away from the hypersurface."""
    gaps = mirror_class_support(points, original_cones, active, coefficients)
    result = {"published_ambient_support_minimum": str(min(g[0] for g in gaps)),
              "witness": None, "grade": "OPEN"}
    if min(g[0] for g in gaps) > 0:
        result.update(witness="Strictly convex in the published ambient fan", grade="PASS")
        return result
    from mirror_cone import multiple_ambient_certificate

    basis = [1, 2, 3, 4, 5]
    alternative = multiple_ambient_certificate(points, dual, original_cones, active, basis,
                                            supports, [coefficients[i] for i in basis])
    result["equivalent_fans_visited"] = alternative["equivalent_fans_visited"]
    if alternative["certified"] is not None:
        result.update(grade="PASS", witness=alternative["certified"])
        return result

    def cy_phase(cones):
        return {wall for cone in cones for wall in combinations(cone, 3)
                if len(set.intersection(*(supports[i] for i in wall))) > 1}

    for power in (3, 4, 5, 6):
        trial = [coefficients[i] + Fraction(i**power, 10**12) for i in range(len(points))]
        try:
            cones, _, _, _, _, _, _ = cone_wall_data(points, dual, trial)
        except ValueError:
            continue
        if cy_phase(cones) != cy_phase(original_cones):
            continue
        exact_gaps = mirror_class_support(points, cones, active, coefficients)
        if min(g[0] for g in exact_gaps) <= 0:
            continue
        result.update(grade="PASS", witness={
            "alternative_cones": cones,
            "minimum_strict_support_gap": str(min(g[0] for g in exact_gaps)),
            "shared_CY_active_wall_count": len(cy_phase(cones)),
        })
        return result
    return result


def dp0_control():
    # 1206.5237 section 3.1, integral basis (D1,D4,D7,D8). The
    # exceptional P2s arise from three distinct points of the weighted
    # projective blow-down. The control collapse is away from D8.
    mori = [[0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1],
            [1, 0, 0, -3], [1, 0, -3, 0], [1, -3, 0, 0]]
    wall = [6, 2, 2, 1]
    on_lines = [dot(curve, wall) for curve in mori]
    restrictions = [1, -3, 0, 0]
    form = {(i, j): a*b for i, a in enumerate(restrictions)
            for j, b in enumerate(restrictions) if i <= j and a*b}
    r, witness = restriction(form)
    ample = [6, 1, 1, 1]
    single = contraction(form, 1, {i: Fraction(value) for i, value in enumerate(ample)})
    single_wall = ample.copy()
    single_wall[1] += int(Fraction(single["step_on_S"]))
    single_pairings = [dot(curve, single_wall) for curve in mori]
    return {"rank": r, "rank_witness": witness, "D4_line_restrictions": restrictions,
            "D4_cube": form[1, 1], "D1_squared_D4": form[0, 0],
            "integral_basis_wall": wall, "Mori_pairings": on_lines,
            "single_contraction": single, "single_wall": single_wall,
            "single_wall_Mori_pairings": single_pairings,
            "zero_curve_rows": [i for i, x in enumerate(on_lines) if not x],
            "grade": ("PASS" if r == 1 and min(on_lines[:4]) > 0 and on_lines[4:] == [0, 0]
                      and min(single_pairings[:5]) > 0 and single_pairings[5] == 0 else "FAIL"),
            "scope": "geometry of one P2 and simultaneous contraction of the two exchanged P2 surfaces"}


def rank_two_fixture():
    # The section of P(O + O(2,2)) over P1 x P1 from the quotient to O.
    # The tautological bundle contracts the section. Both base ruling classes
    # restrict, with pairing matrix ((0,1),(1,0)).
    r, witness = restriction({(0, 1): 1})
    return {"rank": r, "minor": witness, "strict_disjoint_stencil": "EXCLUDED" if r > 1 else "OPEN",
            "scope": "projective bundle control for the rank test; no compact CY claim"}


def pfv_control(anc):
    record = "5-113-4627-main"
    points = [tuple(v) for v in anc.table(record, "dual_points")]
    dual = [tuple(v) for v in anc.table(record, "points")]
    support, active, split, hodge = lattice_invariants(points, dual)
    if split or hodge != 5:
        raise ValueError("Expected favorable five-dimensional mirror basis")
    cones = [tuple(sorted(set(row) - {0})) for row in anc.table(record, "dual_simplices")]
    walls = defaultdict(list)
    for cone in cones:
        for wall in combinations(cone, 3):
            walls[wall].append(next(iter(set(cone)-set(wall))))
    triples = triple_intersections(points, support, walls, active)
    m, k = [anc.table(record, name)[0] for name in ("M_vec", "K_vec")]
    basis = [1, 2, 3, 4, 5]
    if abs(det([points[i] for i in active if i not in basis])) != 1:
        raise ValueError("Mirror basis is not primitive")

    def cubic(a, b, c):
        return triples.get(tuple(sorted((a, b, c))), 0)

    n = [[sum(cubic(a, b, c) * v for c, v in zip(basis, m)) for b in basis] for a in basis]
    determinant = det(n)
    p = [Fraction(det([row[:i] + [v] + row[i+1:] for row, v in zip(n, k)]), determinant)
         for i in range(5)]
    coefficients = defaultdict(Fraction, zip(basis, p))
    mirror_cone = mirror_p_cert(points, dual, cones, support, active, coefficients)
    c2 = [sum(cubic(a, b, c) for b, c in combinations(active, 2)) for a in basis]
    # Integral-period polynomial coefficients modulo integral shifts.
    shifts = [sum(symmetric_shift(cubic, a, b)*v for b, v in zip(basis, m)) for a in basis]
    shift0 = Fraction(dot(c2, m), 24)
    integral_monodromies = period_monodromy(cubic, c2, basis)
    charge = -Fraction(dot(m, k), 2)
    bound = Fraction(2+113+5, 2)
    # Recompute the two leading GV terms from ancillary curve rows in D1..D5 basis.
    gv = [item for row in anc.table(record, "dual_curves_gv") for item in row]
    curves = anc.table(record, "dual_curves")
    terms = []
    for row, number in zip(curves, gv, strict=True):
        q = row[1:6]
        amplitude = dot(m, q)*number
        if amplitude:
            terms.append((dot(p, q), q, number, amplitude))
    first, second = sorted(terms)[:2]
    alpha, _, _, a = first
    beta, _, _, b = second
    delta = -alpha*a/(beta*b)
    fractional_gap = beta-alpha
    y0 = log(float(1/delta))/(2*pi*float(fractional_gap))
    leading_w0 = abs(float(delta)**float(alpha/fractional_gap) * (a+b*float(delta))) / (2**1.5*pi**2.5)
    # Include the leading K_eff derivative on the imaginary racetrack valley.
    from scipy.optimize import brentq

    def fterm(y):
        return float(a)*(pi*float(alpha)+1/y) + float(b)*(pi*float(beta)+1/y)*exp(
            -2*pi*float(fractional_gap)*y)

    y = brentq(fterm, y0*0.99, y0*1.01)
    gs = 1/y
    w0 = abs(exp(-2*pi*float(alpha)*y)*(a+b*exp(-2*pi*float(fractional_gap)*y)))/(2**1.5*pi**2.5)
    cubic_p = sum(cubic(a, b, c)*pa*pb*pc for (a, pa), (b, pb), (c, pc)
                  in product(zip(basis, p), repeat=3))
    omega2 = float(Fraction(4, 3)*cubic_p)/gs**3
    # The source's corrected volume record is in string frame.
    volume_str = anc.table(record, "corrected_cy_vol", float)[0][0]
    gs_record = anc.table(record, "g_s", float)[0][0]
    volume_e = volume_str/gs_record**1.5
    mass_gev = sqrt(gs)*w0/(4*volume_e*sqrt(omega2))*2.435e18
    grade = ("PASS" if dot(k, p) == 0 and 0 < charge <= bound
             and all(x.denominator == 1 for x in [*shifts, shift0])
             and all(integral_monodromies) else "FAIL")
    return {"M_published": m, "K_published": k, "K_in_minus_sign_equation": [-v for v in k],
            "N": n, "N_det": determinant, "p": [str(v) for v in p], "K_dot_p": str(dot(k, p)),
            "mirror_cone_grade": mirror_cone["grade"], "mirror_cone_certificate": mirror_cone,
            "mirror_c2": c2,
            "period_linear_shift_mod_Z": [str(v % 1) for v in shifts],
            "period_constant_shift": str(shift0),
            "integral_symplectic_monodromy_generators": integral_monodromies,
            "curvature_L": str(bound), "flux_charge": str(charge), "mobile": str(bound-charge),
            "terms": [[str(action), q, gv_number, amplitude] for action, q, gv_number, amplitude in (first, second)],
            "derivative_only_abs_W0": leading_w0,
            "two_term_gs": gs, "two_term_abs_W0": w0, "LCS_m32_GeV": mass_gev,
            "VE_from_published_corrected_volume": volume_e, "pfv_algebra_grade": grade,
            "M02_mass_filter": "PASS" if 1e10 <= mass_gev <= 1e12 else "FAIL",
            "scope": "original published PFV lattice and leading racetrack; no collapse or new flux search"}


def aule_control(table):
    row = table.loc[table["name"] == "aule"].iloc[0]
    m, k = row["M vector"], row["K vector"]
    curvature = Fraction(2 + int(row["h11"]) + int(row["h21"]), 2)
    charge = -Fraction(dot(m, k), 2)
    # SUSY AdS relation in 4D reduced Planck units, independent of W0.
    mass = sqrt(-float(row["V AdS"])/3)*2.435e18
    return {"L": int(curvature), "Q_flux": int(charge), "literal_mobile": int(curvature-charge),
            "m32_GeV_from_SUSY_V": mass, "M02_mass_filter": "PASS" if 1e10 <= mass <= 1e12 else "FAIL",
            "SUSY_gs": float(row["SUSY gs"]), "SUSY_abs_W0": float(abs(row["SUSY W0"])),
            "scope": "calibration of the mass window only; published uplift charge accounting"}
