"""Repair approximate feasible witnesses using exact linear equalities."""
from fractions import Fraction as F
import json

import numpy as np
from scipy.linalg import qr
from sympy import Matrix
from sympy.polys.matrices import DomainMatrix

from attack1_probe import HERE, primal, system
from farkas_probe import exact_vector


def reconstruct(ctx, eq, sc, psd, fixed=None):
    pin = None if fixed is None else float(fixed)
    state_keys = ("M_sc_s", "M_0p_s", "M_4p_s", "M_04_s")
    vector_keys = ("v_pole_s", "v_a3_s", "v_a3sq_s", "v_g0_s", "v_f0_s")
    float_rows = np.vstack((eq[state_keys[0]][sc], *(eq[key][psd] for key in state_keys[1:]),
                            *(eq[key] for key in vector_keys)))
    _, spectrum, rotation = np.linalg.svd(float_rows, full_matrices=False)
    whitener = (rotation / np.maximum(spectrum/spectrum[0], 1e-14)[:, None])
    direct_eq = {key: eq[key] @ whitener.T for key in (*state_keys, *vector_keys)}
    obs, x = primal(direct_eq, sc, psd, fixed=pin, mode="direct", tol=1e-9, keep_witness=True)
    n, k = int(sc.sum()), int(psd.sum())
    # Convert the witness to raw coordinates. For PSD blocks use (a,b,c)
    # with matrix [[a+b,c],[c,a-b]] and certify a >= 0 and a² >= b²+c².
    sc_norms = eq["sc_norms_eq"][sc]
    psd_norms = eq["psd_norms_eq"][psd]
    weights = exact_vector(np.maximum(x[:n], 0) / sc_norms)
    g = F(max(float(x[n]), 0))
    native = x[n+1:n+1+3*k].reshape((k, 3))
    base = np.maximum(native[:, 0], np.hypot(native[:, 1], native[:, 2]) + 1e-10)
    blocks = [exact_vector(row) for row in
              np.column_stack((base, native[:, 1:])) / psd_norms[:, None]]
    f = F(float(x[n+1+3*k]))
    if fixed is None:
        a = F(float(x[-1]))/2
        t = (F(float(x[-3]))+F(float(x[-2])))/2
    else:
        a, t = fixed, fixed**2

    scalar = [exact_vector(row) for row in ctx["M_sc_raw"][sc]]
    triplets = list(zip(*(ctx[key][psd] for key in ("M_0p_raw", "M_4p_raw", "M_04_raw"))))
    block0, block1, block2 = [], [], []
    for r0, r1, r2 in triplets:
        u, v, c = map(exact_vector, (r0, r1, r2))
        block0.append([x+y for x,y in zip(u,v)])
        block1.append([x-y for x,y in zip(u,v)])
        block2.append(c)
    f_col, g_col = (exact_vector(-ctx[key]) for key in ("v_f0_f", "v_g0_f"))
    p, va, vt = (exact_vector(ctx[key]) for key in ("v_pole_f", "v_a3_f", "v_a3sq_f"))
    target = [pp + a*aa + t*tt for pp, aa, tt in zip(p,va,vt)]

    def physical_rhs():
        result = [f*ff+g*gg for ff,gg in zip(f_col,g_col)]
        for coef, row in zip(weights, scalar):
            result = [val+coef*entry for val,entry in zip(result,row)]
        for coef, row0, row1, row2 in zip(blocks, block0, block1, block2):
            aa, bb, cc = coef
            result = [val+aa*u+bb*v+cc*z for val,u,v,z in zip(result,row0,row1,row2)]
        return result

    u, v = (eq[key][psd] for key in ("M_0p_s", "M_4p_s"))
    block_slack = base - np.hypot(native[:, 1], native[:, 2])
    float_cols = np.vstack((eq["M_sc_s"][sc], -eq["v_g0_s"], u+v, u-v,
                            eq["M_04_s"][psd], -eq["v_f0_s"]))
    caps = np.r_[np.maximum(x[:n], 0), max(x[n],0), block_slack,
                 block_slack/2, block_slack/2, max(abs(float(f)),1.)]
    all_cols = [*scalar, g_col, *block0, *block1, *block2, f_col]
    m = len(target)
    scaled = whitener @ (float_cols*caps[:, None]).T
    _, r, order = qr(scaled, pivoting=True, mode="economic")
    rank = int(np.count_nonzero(np.abs(r.diagonal()) > 1e-13*abs(r[0,0])))
    chosen = order[:rank]
    _, _, row_order = qr(scaled[:, chosen].T, pivoting=True, mode="economic")
    active_rows = row_order[:rank]
    residual = [rhs-lhs for rhs,lhs in zip(target,physical_rhs())]
    matrix = DomainMatrix.from_Matrix(Matrix([[all_cols[i][j] for i in chosen]
                                             for j in active_rows])).to_field()
    rhs = DomainMatrix.from_Matrix(Matrix([residual[j] for j in active_rows])).convert_to(matrix.domain)
    fix = matrix.lu_solve(rhs).to_Matrix()
    for i, correction in zip(chosen, fix):
        inc = F(int(correction.p), int(correction.q))
        if i < n:
            weights[i] += inc
        elif i == n:
            g += inc
        elif i == n+3*k+1:
            f += inc
        else:
            component, index = divmod(i-n-1, k)
            blocks[index][component] += inc
    slack = [aa*aa-bb*bb-cc*cc for aa,bb,cc in blocks]
    exact_equalities = physical_rhs() == target
    record = {
        "status_before_repair": obs["status"], "a3": str(a), "a3sq": str(t),
        "a3_float": float(a), "a3sq_float": float(t),
        "raw_cone": {
            "min_scalar": float(min(weights)), "g0": float(g),
            "min_block_trace_half": float(min(x[0] for x in blocks)),
            "min_block_determinant": float(min(slack)),
            "schur_slack": float(t-a*a),
        },
        "exact_equalities": exact_equalities, "equations": m, "correction_rank": rank,
        "remaining_absolute_residual_max": float(max(abs(a-b) for a,b in zip(physical_rhs(),target))),
        "proved": exact_equalities and min(weights) >= 0 and g >= 0
                  and min(slack) >= 0 and min(x[0] for x in blocks) >= 0 and t >= a*a,
    }
    return record


def run():
    ctx, eq, bs, bp = system()
    output = {}
    for label, cap, fixed in [
        ("b41_physical", 41, None),
        ("b45_physical", 45, None),
        ("full_fixed_2.995", np.inf, F("2.995")),
        ("full_fixed_3.0", np.inf, F("3.0")),
        ("full_fixed_3.00625", np.inf, F("3.00625")),
    ]:
        record = reconstruct(ctx, eq, bs <= cap, bp <= cap, fixed)
        print(label, record, flush=True)
        output[label] = record
    with (HERE / "primal_results.json").open("w") as handle:
        json.dump(output, handle, indent=2, allow_nan=False)
        handle.write("\n")


if __name__ == "__main__":
    run()
