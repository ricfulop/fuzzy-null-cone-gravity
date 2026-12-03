"""Exact rational active-set repair of near-feasible finite moment witnesses."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256

import numpy as np
from scipy.linalg import qr
from sympy import Matrix

from campaign import HERE, LAM, lower, select
from grid import Grid, heavy
from interference import NAMES, DEGREES, partial_wave_map
from joint import solve


def wave_rows():
    one = partial_wave_map(LAM)
    return np.vstack([one*np.array([s**(n+4) for n in DEGREES])
                      for s in (.5,.75,1.)])


def dyadic_dot(row, weights):
    """Sum products of binary64 numbers with a single exact denominator."""
    co, ex = np.frexp(row)
    ma = np.ldexp(co, 53).astype(np.int64)
    terms = [(int(a)*int(b), int(i)+int(j))
             for a, b, i, j in zip(ma, weights[0], ex, weights[1]) if a and b]
    if not terms:
        return F(0)
    low = min(exponent for _, exponent in terms)
    integer = sum(value << (exponent-low) for value, exponent in terms)
    return F(integer, 1 << (106-low)) if low < 106 else F(integer << (low-106))


def repair(nn, psd, cn, cp, source, columns, x):
    ns, nb = len(nn), len(psd)
    p, q, c = psd.transpose(1,0,2)
    t, d, off = x[ns:ns+3*nb].reshape(3, nb)
    a, b, w = (t+d)/2, (t-d)/2, off/2
    weights = np.r_[x[:ns], a, b, w, x[ns+3*nb:]]
    mat = np.column_stack((nn.T, p.T, q.T, c.T, -columns))
    eiglo = (t-np.hypot(d,off))/2
    slack = np.minimum(eiglo, cp-(t+np.hypot(d,off))/2)
    room = np.r_[np.minimum(x[:ns],cn-x[:ns]), np.tile(slack,3),
                 np.ones(columns.shape[1])]
    normalized = mat/np.linalg.norm(mat,axis=1)[:,None]
    pivots = qr(normalized*np.maximum(room,0), pivoting=True, mode="r")[1][:len(source)]
    coeff, expo = np.frexp(weights)
    binary = np.ldexp(coeff,53).astype(np.int64), expo
    residual = [F(float(v))-dyadic_dot(row,binary) for row,v in zip(mat,source)]
    left = Matrix([[F(float(val)) for val in row] for row in mat[:,pivots]])
    delta = left.inv(method="DM")*Matrix(residual)
    corrections = {int(i):F(v) for i,v in zip(pivots,delta) if v}
    for row, mismatch in zip(mat,residual):
        assert sum(F(float(row[i]))*d for i,d in corrections.items()) == mismatch

    def fixed(i):
        return F(float(weights[i]))+corrections.get(i,0)

    scalars = [(fixed(i),F(float(cap))-fixed(i)) for i,cap in enumerate(cn)]
    min_scalar = min(min(pair) for pair in scalars)
    psd_margin, cap_margin = None,None
    for i, cap in enumerate(cp):
        aa, bb, ww = (fixed(ns+i+k*nb) for k in range(3))
        value = min(aa,bb,aa*bb-ww**2)
        psd_margin = value if psd_margin is None else min(psd_margin,value)
        if np.isfinite(cap):
            cc = F(float(cap))
            value = min(cc-aa,cc-bb,(cc-aa)*(cc-bb)-ww**2)
            cap_margin = value if cap_margin is None else min(cap_margin,value)
    g = [fixed(len(weights)-len(NAMES)+i) for i in range(len(NAMES))]
    score = sum(sum(F(float(w))*v for w,v in zip(row,g))**2 for row in wave_rows())
    outcome = {
        "exact_equality": True, "exact_psd_and_caps": min(min_scalar, psd_margin, cap_margin) >= 0,
        "scalar_min_slack": float(min_scalar), "psd_min_principal_minor":float(psd_margin),
        "cap_min_principal_minor":float(cap_margin), "max_pivot_correction":float(max(map(abs,corrections.values()),default=0)),
        "partial_wave_l2": float(score)**.5, "within_partial_wave_screen":score <= F(1,16),
        "wilson":dict(zip(NAMES,map(float,g))),
    }
    return outcome, {"dyadic_weights":[float(x).hex() for x in weights],
                     "rational_corrections":{str(i):str(v) for i,v in corrections.items()},
                     "scalar_count":ns,"block_count":nb}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matrix", action="store_true", help="also check refinement and diamond slices")
    parser.add_argument("--output", type=str, default="refinement.json")
    args = parser.parse_args()
    results = []
    pairs = [(8,r) for r in (8,10)]
    if args.matrix:
        pairs = [(factor,r) for factor in (1,4,8,16) for r in (8,10)]
    for factor,r in pairs:
        sys, source, columns = lower(r, .0004)
        data = heavy(Grid(factor,r,q0=.0004), sys,return_impacts=True)
        key = factor == 8
        settings = [("cut_matched",None), ("soft",None)] if key else [("cut_matched",None)]
        if args.matrix and factor in (4,8):
            settings.extend(("cut_matched", b) for b in (40,45,60,100))
        for mode, diamond in settings:
            rays = select(data,diamond)
            numerical,x = solve(*rays,source,columns[mode],wave_rows(),.25,phase=False)
            record = {"R":r,"refinement":factor,"reference":.0004,
                      "mode":mode,"diamond":diamond,"fit":numerical}
            if numerical["status"] in ("Solved","AlmostSolved"):
                outcome, exact = repair(*rays,source,columns[mode],x)
                fitted = outcome["exact_psd_and_caps"] and outcome["within_partial_wave_screen"]
                record["repair"] = outcome
                if fitted and key and diamond is None:
                    path = HERE/f"primal_R{r}_{mode}.json"
                    files = [[*map(float, row)] for row in columns[mode]]
                    exact["source_and_columns_sha256"] = sha256(json.dumps(
                        [source.tolist(),files],allow_nan=False).encode()).hexdigest()
                    path.write_text(json.dumps(exact,separators=(",",":"),allow_nan=False)+"\n")
                    record["witness"] = path.name
            results.append(record)
            print(record,flush=True)
    (HERE/args.output).write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
