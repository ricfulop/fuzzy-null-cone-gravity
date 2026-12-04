"""Exact PFV grading in the MMNS conifold integral frame."""

from fractions import Fraction as F
from itertools import combinations

from ambient import feasibility, positive_sum, rational
from geometry import det_fast, dot

CF = (1,0,0,0,0)
ZERO = (0,)*5


def contract(data, m):
    return [[dot(column,m) for column in slab] for slab in data["cubic"]]


def shifted_c2(data):
    return [c + data["ncf"]*q for c,q in zip(data["c2"],CF)]


def shifts(data, m):
    cubic = data["cubic"]
    linear = []
    for i in range(5):
        row = [cubic[min(i,j)][max(i,j)][max(i,j)] % 2 for j in range(5)]
        linear.append(F(dot(row,m),2))
    return linear, F(dot(shifted_c2(data),m),24)


def solve(matrix, k):
    determinant = det_fast(matrix)
    if not determinant:
        return determinant, None
    solutions = []
    for i in range(len(matrix)):
        altered = [row[:i] + [v] + row[i+1:] for row,v in zip(matrix,k)]
        solutions.append(F(det_fast(altered),determinant))
    return determinant, tuple(solutions)


def noncollapsed(data, rows):
    return [r for r in rows if not (data["ncf"] and tuple(r)==CF)]


def cone_witness(data, p):
    rows = noncollapsed(data, data["curve_normals"] + data["cone_normals"])
    margin = min(dot(row,p) for row in rows)
    if (data["ncf"] and p[0]) or margin <= 0:
        return "FAIL", margin, None
    admissible = []
    for number, fan in enumerate(data["ambient_chambers"]):
        pairs = [(normal,dot(normal,p)) for normal in fan["normals"]]
        active = [normal for normal, gap in pairs if not gap]
        if min(gap for _,gap in pairs) < 0:
            continue
        if not noncollapsed(data,active):
            return "PASS", margin, {"fan_index": number, "active_rows": active}
        admissible.append((number,active))
    # At a spurious ambient wall, combine strict inward directions in all
    # adjacent certified fans. Only rows active at p constrain small steps.
    if admissible:
        target = CF if data["ncf"] else ZERO
        certificate = positive_sum(target, admissible)
        if certificate is not None:
            witness = [{"fan_index": row["cones"], "direction": row["class"],
                        "minimum_active_gap": row["minimum_primitive_gap"]}
                       for row in certificate]
            return "PASS", margin, {"sum_of_inward_directions": witness}
    fans = [(i,c["normals"]) for i,c in enumerate(data["ambient_chambers"])]
    if not data["ncf"]:
        witness = positive_sum(p, fans)
        if witness is not None:
            return "PASS", margin, {"sum_of_strict_ample_classes": witness}
    else:
        witness = conifold_sum(data, p, fans)
        if witness is not None:
            return "PASS", margin, {"positive_reference_and_nef_sum": witness}
    return "OPEN", margin, None


def conifold_sum(data, p, fans):
    """Use a strictly interior reference plus certified nef summands on the wall."""
    ref = list(map(F, data["p"]))
    if list(p) == ref:
        return None
    width = 4
    size = len(fans)*width
    a_ub = []
    for i,normals in fans:
        for _,*row in normals:
            a_ub.append([0]*(i*width) + [-x for x in row] + [0]*(size-(i+1)*width))
    a_eq = [[int(j%width==i) for j in range(size)] for i in range(width)]
    scale = min(dot(row,p)/dot(row,ref) for row in noncollapsed(data,data["curve_normals"]))
    reserve = scale/1024
    residual = [x-reserve*y for x,y in zip(p[1:],ref[1:])]
    result = feasibility(c=[0]*size, A_ub=a_ub, b_ub=[0]*len(a_ub),
                         A_eq=a_eq, b_eq=list(map(float,residual)), bounds=[(None,None)]*size)
    if result.success:
        classes = [rational(result.x[i:i+width]) for i in range(0,size-width,width)]
        classes.append([x-sum(row[i] for row in classes) for i,x in enumerate(residual)])
        if all(dot(normal[1:],row) >= 0 for (_,normals),row in zip(fans,classes)
               for normal in normals):
            return {"reference_weight": str(reserve),
                    "summands": [{"fan_index": i,"vector_with_zero_cf": ["0",*map(str,row)]}
                                 for i,row in enumerate(classes) if any(row)]}
    return None


def bulk_flatness(data,m,k):
    full = contract(data,m)
    start = int(bool(data["ncf"]))
    bulk = [row[start:] for row in full[start:]]
    determinant, p_bulk = solve(bulk,k[start:])
    if p_bulk is None:
        return full, determinant, None, None
    p = (0,)*start + p_bulk
    return full, determinant, p, dot(k,p)


def check(data, m, k, budget, cached=None, search_lattice=True):
    full, determinant, p, flatness = cached or bulk_flatness(data,m,k)
    charge = -F(dot(m,k),2)
    linear, constant = shifts(data,m)
    checks = {
        "n_invertible": determinant != 0,
        "bulk_orthogonality": flatness == 0,
        "linear_period_integral": all(x.denominator==1 for x in linear),
        "constant_period_integral": constant.denominator==1,
        "lattice": all(type(v) is int for v in m+k)
                   and (not search_lattice or (m[0]>0 and all(v%2==0 for v in m))),
        "tadpole": 0 < charge <= budget,
    }
    cone_grade, margin, witness = "OPEN", None, None
    bulk_charge, throat_offset = None, None
    if p is not None:
        cone_grade, margin, witness = cone_witness(data,p)
        if data["ncf"]:
            np_full = [dot(row,p) for row in full]
            bulk_charge = -F(dot(m,np_full),2)
            throat_offset = np_full[0]-k[0]
    checks["cone"] = cone_grade
    checks["positive_bulk_charge"] = bulk_charge > 0 if data["ncf"] and p is not None else not data["ncf"]
    checks["positive_throat"] = throat_offset > 0 if data["ncf"] and p is not None else not data["ncf"]
    return {"M": list(m), "K_published_sign": list(k), "K_for_minus_equation": [-v for v in k],
            "Q": str(charge), "margin": str(budget-charge),
            "p": list(map(str,p)) if p is not None else None,
            "det_N": determinant, "K_dot_p": str(flatness) if flatness is not None else None,
            "cone_margin": str(margin) if margin is not None else None, "cone_witness": witness,
            "period_linear_shifts": list(map(str,linear)), "period_constant_shift": str(constant),
            "bulk_Q": None if bulk_charge is None else str(bulk_charge),
            "K_prime": None if throat_offset is None else str(throat_offset),
            "all_even_K": all(v%2==0 for v in k), "checks": checks,
            "gs_at_perturbative_order": "free, Im(tau) = 1/g_s",
            "W0_polynomial_on_flat_locus": "0" if flatness == 0 else None,
            "throat_exp_coefficient_over_gs": (
                str(throat_offset/F(data["ncf"]*m[0])) if throat_offset is not None and m[0] else None
            )}


def monodromy(data):
    """Rebuild DKMMR integral LCS shifts and test the symplectic pairing."""
    cubic = data["cubic"]
    c2 = data["c2"]
    n = 6
    results = []
    for k in range(5):
        matrix = [[int(i==j) for j in range(2*n)] for i in range(2*n)]
        matrix[1+k][0] = 1
        matrix[n][0] = F(c2[k],12)+F(cubic[k][k][k],6)
        matrix[n][n+1+k] = -1
        for i in range(5):
            sym = F(cubic[min(i,k)][max(i,k)][max(i,k)],2)
            matrix[n+1+i][0] = sym - F(cubic[i][k][k],2)
            matrix[n][1+i] = sym + F(cubic[i][k][k],2)
            for j in range(5):
                matrix[n+1+i][1+j] = -cubic[i][j][k]
        cols = list(zip(*matrix))
        results.append(all(F(v).denominator==1 for col in cols for v in col) and
                       all(dot(cols[i][:n],cols[j][n:])-dot(cols[i][n:],cols[j][:n])
                           == int(j==i+n)-int(i==j+n) for i,j in combinations(range(2*n),2)))
    return results
