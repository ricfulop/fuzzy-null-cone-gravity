"""Radial brackets on the finite-reference MHV island.

Every inside point has a rational primal. Every outside point has a rational
support inequality valid on the entire declared support, including every
allowed spin and the unbounded Bessel rays. The cap dual sign is a support
inequality, with a nonnegative upper matrix budget for capped rays.
"""
from fractions import Fraction as F
from math import isqrt

import numpy as np
from scipy.optimize import linprog

import exact as ex
import reproduce as rp
import solver

# Integer approximations to equiangular directions. No trig enters the certificates.
DIRECTIONS = ((4,0), (4,1), (7,4), (1,1), (4,7), (1,4), (0,4), (-1,4),
              (-4,7), (-1,1), (-7,4), (-4,1), (-4,0), (-4,-1), (-7,-4),
              (-1,-1), (-4,-7), (-1,-4), (0,-4), (1,-4), (4,-7),
              (1,-1), (7,-4), (4,-1))
CASE = dict(r=8, q0=.0004, E=.01, p_min=.01, factor=4, J=600)


def exact_y(y):
    return [F(round(float(v) / np.max(np.abs(y)) * 2**38), 2**38) for v in y]


def cols_dot(rows, y):
    idx = [i for i, q in enumerate(y) if q]
    dyadic = [ex.dyadic(y[i]) for i in idx]
    return [ex.exact_dot(row, dyadic) for row in rows[:, idx]]


def trace_upper(a, b, c):
    """Dyadic upper bound on tr(positive part), offdiag c/2.

    The eigenvalue gap is sqrt((a-b)^2 + c^2). Use integer ceil at 48 bits.
    When both eigenvalues already have the same sign, no root is needed.
    """
    if 4*a*b >= c*c:
        return a+b if a >= 0 and b >= 0 else F(0)
    square = ((a-b)**2 + c*c) * 2**96
    root = isqrt(square.numerator // square.denominator)
    if root * root * square.denominator < square.numerator:
        root += 1
    return (a+b+F(root, 2**48))/2


def support(model, y, terms=False):
    R = model["rays"]
    s, a, b, c = (cols_dot(rows, y) for rows in (R.nn, *R.psd.transpose(1, 0, 2)))
    budget = [max(F(0), v)*ex.to_frac(cap) for v, cap in zip(s, R.cn)]
    for cap, A, B, C in zip(R.cp, a, b, c):
        if np.isfinite(cap):
            budget.append(ex.to_frac(cap)*trace_upper(A,B,C))
        elif not (A <= 0 and B <= 0 and 4*A*B >= C*C):
            return None
    return budget if terms else sum(budget, F(0))


def pairing(y, v):
    return sum((a*b for a,b in zip(y,v) if a), F(0))


def certificate(model, center, d, y, cached_budget=None):
    dy = pairing(y, [sum((ex.to_frac(z)*n for z,n in zip(row,d)), F(0)) for row in model["C"]])
    if dy <= 0:
        return None
    cap = support(model, y) if cached_budget is None else cached_budget
    if cap is None:
        return None
    top = (cap - pairing(y, rp.target(model, center)))/dy
    return top, y, cap


def initial_duals(model):
    # Any direction within the 2D plane has nonzero projection into the
    # reference pair for this grid, or can be handled by the conic dual.
    sensitivities = ((1,0), (0,1), (-1,0), (0,-1),
                     (1,-1), (-1,1), (1,1), (-1,-1))
    for a,b in sensitivities:
        y = [F(0)] * (len(model["source"])-2) + [F(a),F(b)]
        yield y, support(model, y)


def numerical_edge(model, center, d, ids):
    nn, psd, cn, cp, _ = rp.subset(model, ids, [])
    C = (model["C"] @ np.array(d))[:, None]
    b = np.asarray([float(v) for v in rp.target(model, center)])
    offset = rp.WAVE @ np.array([float(center[i]) for i in range(4)])
    wave = (rp.WAVE @ np.array(d))[:,None]
    info, _ = solver.joint(nn, psd, cn, cp, b, C, phase=False, objective=np.array([-1.]),
                          wave=wave, wave_limit=.25, wave_offset=offset, max_iter=120)
    return info


def main():
    model = rp.make(CASE)
    if (rp.HERE / "certificates/scan_8_0.0004_4.json").exists():
        seed = rp.read("certificates/scan_8_0.0004_4.json")
    else:
        seed = rp.find(model)
    center = {i:F(round(v*1024),1024) for i,v in enumerate(seed["wilson"])}
    witness = rp.find(model, fixed=center, tries=[(5,8,600), (3,4,600)])
    assert "weights" in witness, witness
    rp.write("boundary_witnesses/center.json", witness)
    duals = list(initial_duals(model))
    ids = rp.active(model, 5, 8, 600)
    rays = []
    details = dict(case=CASE, center=list(map(str, center.values())),
                   coordinates=list(("g0", "g2", "g3", "g4")),
                   scope="fixed g0, g4; a3=f0=0; capped finite reference MHV plus mixed row",
                   tree_points={"type_II":{"g0":"2*zeta(3)","g2":"zeta(5)","g3":"2*zeta(3)^2", "a3":0,"f0":0,
                                           "classification":"undecided"},
                                "heterotic_Attack_1_control":{"g0":"2*zeta(3)+1","a3":0,"f0":0,
                                           "qualification":"Attack 1 tree MHV control has dilaton exchange",
                                           "classification":"undecided"}},
                   rays=rays)
    for i, (a,b) in enumerate(DIRECTIONS):
        d = (0,a,b,0)
        info = numerical_edge(model, center, d, ids)
        estimate = info.get("wilson", [0])[0]
        ynum = info.get("row_dual")
        if ynum is not None and np.all(np.isfinite(ynum)) and np.any(ynum):
            y = exact_y(ynum)
            found = certificate(model, center, d, y)
            if found is not None:
                duals.append((y, found[2]))
        candidates = [c for y, budget in duals
                      if (c := certificate(model, center, d, y, budget)) is not None]
        top, y, budget = min(candidates, key=lambda c:c[0])
        outside = F(top.numerator*1000//top.denominator+1,1000)
        assert outside > 0
        record = None
        bound = None
        for multiplier in (0.98,.85,.65,.4,.15,.05,.01):
            bound = F(max(1, int(multiplier*min(max(estimate,.01),float(top))*4096)),4096)
            inside = {k:center[k]+bound*d[k] for k in center}
            record = rp.find(model, fixed=inside, tries=[(5,8,600)])
            if "weights" in record:
                break
        assert record is not None and "weights" in record, (i, record)
        assert bound < outside
        path = f"boundary_witnesses/ray_{i:02}.json"
        rp.write(path, record)
        outside_v = {k:center[k]+outside*d[k] for k in center}
        deficit = pairing(y, rp.target(model,outside_v))-budget
        assert deficit > 0
        rays.append(dict(direction=d, inside=str(bound), outside=str(outside),
                         inside_witness=path, y=list(map(str,y)), cap_support_upper=str(budget),
                         outside_deficit=str(deficit), reduced_numerical_crossing=estimate,
                         solve_status=info["status"]))
        rp.write("island_boundary.json", details)
        print(i, "bracket", float(bound),float(outside), "estimated", estimate, flush=True)


def tighten():
    """Improve upper endpoints using the diagonal F2/B3/reference projection.

    HiGHS proposes duals. The dual sign and support inequality are verified
    on all capped blocks and the zero projection of the unbounded tail.
    """
    model = rp.make(CASE)
    details = rp.read("island_boundary.json")
    center = dict(enumerate(map(F, details["center"])))
    R = model["rays"]
    w = CASE["r"] + 1
    rows = np.r_[np.arange(w,3*w),4*w,4*w+1]
    finite = np.isfinite(R.cp)
    assert not R.psd[~finite][:,:,rows].any()
    caps = np.r_[R.cn, R.cp[finite], R.cp[finite]]
    ray_rows = np.vstack([R.nn[:,rows], R.psd[finite,0][:,rows], R.psd[finite,1][:,rows]])
    scaled = ray_rows.T*caps
    b = np.array([float(v) for v in rp.target(model,center)])[rows]
    factor = 1/np.maximum(np.max(np.abs(scaled),axis=1),np.abs(b))
    for i, row in enumerate(details["rays"]):
        d = row["direction"]
        direction = model["C"][rows]@np.array(d)
        mat = np.column_stack([scaled,-direction])*factor[:,None]
        obj = np.zeros(len(caps)+1)
        obj[-1] = -1
        upper = np.ones(len(obj))
        upper[-1] = np.inf
        sol = linprog(obj, A_eq=mat, b_eq=b*factor,
                      bounds=np.column_stack([np.zeros(len(obj)),upper]), method="highs-ds")
        if not sol.success:
            continue
        y = [F(0)] * len(model["source"])
        for k, q in zip(rows,exact_y(sol.eqlin.marginals*factor)):
            y[k] = q
        found = certificate(model, center, d, y)
        if found is None:
            continue
        top, _, budget = found
        outside = F(top.numerator*1000//top.denominator+1,1000)
        if not F(row["inside"]) < outside < F(row["outside"]):
            continue
        outside_v = {k:center[k]+outside*d[k] for k in center}
        deficit = pairing(y,rp.target(model,outside_v))-budget
        assert deficit > 0
        row.update(outside=str(outside),y=list(map(str,y)),cap_support_upper=str(budget),
                   outside_deficit=str(deficit),outside_search="20-row diagonal LP")
        rp.write("island_boundary.json",details)
        print("Tightened",i,float(outside),flush=True)

def wave_norm2(coeffs):
    return sum(ex.exact_dot(row,coeffs)**2 for row in rp.WAVE)


def screened():
    """Add exact upper endpoints from the historical wave-norm screen."""
    details = rp.read("island_boundary.json")
    details["screened_scope"] = "Additional equal-helicity tree-contact norm <= 1/4, at s=1/2,3/4,1 and J=0,2,4"
    point = list(map(F,details["center"]))
    denominator = 2**16
    for row in details["rays"]:
        d = row["direction"]
        def norm2(k):
            return wave_norm2([v+F(k,denominator)*n for v,n in zip(point,d)])
        lo, hi = 0, denominator
        assert norm2(lo) < F(1,16)
        while norm2(hi) <= F(1,16):
            hi *= 2
        while hi-lo > 1:
            mid = (hi+lo)//2
            if norm2(mid) > F(1,16):
                hi = mid
            else:
                lo = mid
        bound = F(hi,denominator)
        assert F(row["inside"]) < bound
        row.update(screened_outside=str(bound),screened_outside_norm2=str(norm2(hi)))
    rp.write("island_boundary.json",details)

def verify(model, details, count=None):
    center = dict(enumerate(map(F, details["center"])))
    assert rp.check(model, rp.read("boundary_witnesses/center.json"))
    for row in details["rays"][:count]:
        witness = rp.read(row["inside_witness"])
        d = row["direction"]
        a, b = F(row["inside"]), F(row["outside"])
        assert 0 < a < b
        assert {int(k):F(v) for k,v in witness["fixed"].items()} == {k:center[k]+a*d[k] for k in center}
        assert rp.check(model, witness)
        if "screened_outside" in row:
            t = F(row["screened_outside"])
            assert a < t
            w2 = wave_norm2([v+t*n for v,n in zip(center.values(), d)])
            assert w2 == F(row["screened_outside_norm2"]) > F(1,16)
        y = list(map(F,row["y"]))
        cap = support(model, y)
        assert cap == F(row["cap_support_upper"])
        outside = {k:center[k]+b*d[k] for k in center}
        assert pairing(y, rp.target(model,outside))-cap == F(row["outside_deficit"]) > 0


if __name__ == "__main__":
    import sys
    if "--screened" in sys.argv:
        screened()
    elif "--tighten" in sys.argv:
        tighten()
    else:
        main()
        screened()
