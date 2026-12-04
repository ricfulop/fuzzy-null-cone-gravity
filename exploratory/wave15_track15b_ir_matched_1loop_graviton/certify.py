"""Exact capped diagonal Farkas bounds for the B3 and reference subsystem."""

from fractions import Fraction as F
from hashlib import sha256
from math import ceil, isqrt, lcm
import json

import numpy as np
from scipy.linalg import qr
from scipy.optimize import linprog
from scipy.sparse import eye, hstack
from sympy import Matrix

from campaign import HERE, LAM, DIAMONDS, lower
from grid import Grid, heavy
from refine import wave_rows

S = 10**12
BALL = F(1, 10**9)


def rational(x):
    return F.from_float(float(x))


def pairing(a, y):
    return sum((rational(v)*w for v,w in zip(a,y) if w and v), F(0))


def rounded_rows(ray, y):
    denominator = lcm(*(v.denominator for v in y))
    integer_weights = [int(v*denominator)*S for v in y]
    coeff, exponent = np.frexp(ray)
    mantissa = np.ldexp(coeff,53).astype(np.int64)
    results = []
    for row, powers in zip(mantissa,exponent):
        low = int(min(powers))
        total = sum((int(a)*b) << (int(i)-low)
                    for a,b,i in zip(row,integer_weights,powers) if a and b)
        if low <= 53:
            results.append(round(F(total,denominator << (53-low))))
        else:
            results.append(round(F(total << (low-53),denominator)))
    return results


def rational_separator(columns, y):
    pivot = qr(columns.T, pivoting=True)[2][:columns.shape[1]]
    result = [F(round(v*S), S) for v in y]
    for i in pivot:
        result[i] = F(0)
    square = Matrix([[rational(v) for v in columns[i]] for i in pivot]).T
    rhs = Matrix([-pairing(col, result) for col in columns.T])
    values = square.inv() * rhs
    for i, v in zip(pivot, values):
        result[i] = F(v)
    size = sum(map(abs, result))
    return [v/size for v in result] if size else None


def restricted(r, reference, factor):
    sys, source, contacts = lower(r, reference)
    width = r+1
    rows = np.r_[np.arange(2*width, 3*width), 4*width, 4*width+1]
    nn, psd, cn, cp, _, bn, bp = heavy(Grid(factor,r,q0=reference), sys, return_impacts=True)
    finite = np.isfinite(cp)
    assert not np.any(psd[:,2,rows])
    assert not np.any(psd[~finite][:,:,rows])
    ray = np.vstack([nn[:,rows], psd[finite][:,0,rows], psd[finite][:,1,rows]])
    return ray, np.r_[cn,cp[finite],cp[finite]]/LAM, np.r_[bn,bp[finite],bp[finite]], \
        source[rows], {mode: v[rows] for mode,v in contacts.items()}


def fit(ray, cap, source, columns):
    q, _ = np.linalg.qr(columns, mode="complete")
    transform = q[:, columns.shape[1]:]
    b = source @ transform
    a = (ray @ transform)*cap[:,None]
    units = 1/max(np.max(abs(b)), 1e-12)
    solve = linprog(np.r_[b*units, np.ones(len(a))],
        A_ub=hstack([-a*units,-eye(len(a))],format="csc"), b_ub=np.zeros(len(a)),
        bounds=[(-1,1)]*len(b)+[(0,None)]*len(a), method="highs",
        options={"time_limit":30})
    if not solve.success or solve.fun > -1e-9:
        return None
    return rational_separator(columns, transform @ solve.x[:len(b)])


def wave_support(columns,y):
    """Find a rational dual physical-wave map and bound its Euclidean norm."""
    m = Matrix([[rational(v) for v in row] for row in wave_rows()])
    v = Matrix([pairing(col,y) for col in columns.T])
    z = m*(m.T*m).inv()*v
    assert m.T*z == v
    norm_sq = sum(F(x)**2 for x in z)
    f = norm_sq*S*S
    upper = F(isqrt(f.numerator//f.denominator)+1,S)
    return upper, [str(x) for x in z]


def audit(ray, caps, support, source, columns, y, wave_limit=None):
    e = ceil(S*BALL+F(1,2))
    b = round(S*pairing(source,y))
    eb = e
    if wave_limit is None:
        assert all(pairing(col,y) == 0 for col in columns.T)
    else:
        norm,z = wave_support(columns,y)
        eb += ceil(S*norm*wave_limit)
    a = rounded_rows(ray,y)
    c = [ceil(S*rational(cap)) for cap in caps]
    costs = [max(0,e-ai)*ci for ai,ci in zip(a,c)]
    cap_budget = sum(costs)
    margin = F(-S*(b+eb)-cap_budget, S*S)
    result = dict(rhs=b, radius=e, rhs_radius=eb, budget=cap_budget, deficit=float(margin),
                  y=[str(v) for v in y], rows=len(a), adverse=sum(k>0 for k in costs),
                  data_sha256=sha256(json.dumps([a,c]).encode()).hexdigest(),
                  worst_cap_cost=float(F(max(costs),S*S)),
                  worst_cap_impact=float(support[int(np.argmax(costs))]),
                  diamond_deficit={str(cut):float(F(-S*(b+eb)-sum(
                      k for bi,k in zip(support,costs) if bi <= cut),S*S)) for cut in DIAMONDS})
    if wave_limit is not None:
        result.update(wave_limit=float(wave_limit), wave_dual=z, wave_dual_norm_upper=str(norm),
            required_wave_norm_lower=float(F(-S*(b+e)-cap_budget,S*S)/norm))
    return result, [(ai,ci) for ai,ci in zip(a,c) if ai < e]


def lean_case(name, info, rows):
    e, eb, b, budget = (info[key] for key in ("radius", "rhs_radius", "rhs", "budget"))
    pieces, checks, output = [], [], []
    for i in range(0, len(rows), 64):
        chunk = rows[i:i+64]
        variable = f"{name}Part{i//64}"
        pieces.append(variable)
        cost = sum(max(0,e-ai)*ci for ai,ci in chunk)
        output += [f"def {variable} : List (Int × Int) := [{', '.join(f'({a},{c})' for a,c in chunk)}]",
                   f"theorem {variable}Cost : deficit {e} {variable} = {cost} := by decide"]
        checks.append(variable+"Cost")
    output += [
        f"def {name}Rows : List (Int × Int) := {' ++ '.join(pieces) if pieces else '[]'}",
        f"def {name}Rhs : Int := {b}",
        f"theorem {name}Sign : decide (scale * ({name}Rhs + {eb}) + {budget} < 0) = true := by decide",
        f"theorem {name}NoGo (D Q db : Int) (xs ds : List Int)",
        f"    (hD : 1 ≤ D) (hQ : 1 ≤ Q) (hdb : -Q * {eb} ≤ db ∧ db ≤ Q * {eb})",
        f"    (hx : valid D Q {e} {name}Rows xs ds)",
        f"    (hLe : value Q {name}Rows xs ds ≤ D * (Q * {name}Rhs + db)) : False := by",
        f"  apply capped_ball D Q db xs ds {name}Rows {e} {eb} {name}Rhs {budget}",
        f"    hD hQ hdb hx hLe ?_ {name}Sign",
    ]
    if checks:
        output += [f"  simp only [{name}Rows, deficit_append, {', '.join(checks)}]", "  decide"]
    else:
        output += ["  decide"]
    output += [f"#print axioms {name}NoGo"]
    return output


def main():
    header = [(HERE/"gate0_soundness.lean").read_text(),
              (HERE/"capped_reduction.lean.inc").read_text()]
    output = list(header)
    results = {}
    for reference in (.0001,.0004):
        for r in (8,10):
            ray, cap, _, b, columns = restricted(r,reference,4)
            multipliers = {mode:fit(ray,cap,b,v) for mode,v in columns.items()}
            for factor in (1,4,8,16):
                if not any(v is not None for v in multipliers.values()):
                    for mode in columns:
                        name = f"r{r}q{round(reference*10000)}x{factor}{mode.replace('_','').title()}"
                        results[name] = {"deficit":None}
                    continue
                ray, cap, support, b, columns = restricted(r,reference,factor)
                tests = [(mode,v,multipliers[mode],None) for mode,v in columns.items()]
                if reference == .0001:
                    tests.append(("soft_norm",columns["soft"],multipliers["none"],F(1,5)))
                for mode, v, y, wave_limit in tests:
                    name = f"r{r}q{round(reference*10000)}x{factor}{mode.replace('_','').title()}"
                    if y is None:
                        results[name] = {"deficit":None}
                        continue
                    info, rows = audit(ray,cap,support,b,v,y,wave_limit)
                    results[name] = info
                    print(name, info["deficit"], flush=True)
                    if info["deficit"] > 0 and factor == 8:
                        output.extend(lean_case(name, info, rows))
                (HERE/"certificates.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
                (HERE/"Wave15.lean").write_text("\n".join([*output,"end Gate2"])+"\n")
    (HERE/"certificates.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
