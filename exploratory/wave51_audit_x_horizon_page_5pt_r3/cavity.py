"""Principal-series cell reconstruction and independent compact diagnostics."""
import json
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy import linalg, sparse

HERE = Path(__file__).resolve().parent
DESIGN = json.loads((HERE / "design_gate.json").read_text())["h1"]


def representation(k2, shells, ctx=None):
    labels = [(j, m) for j in range(k2, k2 + 2 * shells + 1, 2)
              for m in range(-j, j + 1, 2)]
    index = {label: i for i, label in enumerate(labels)}
    n = len(labels)
    make = (lambda: np.zeros((n, n), complex)) if ctx is None else (lambda: ctx.zeros(n))
    root = np.sqrt if ctx is None else ctx.sqrt
    l, z, b, d = (make() for _ in range(4))
    half = 0.5 if ctx is None else ctx.mpf(1) / 2
    k = k2 * half

    def link(j):
        return 1j * root((j*j - k*k) * (j*j + 1) / (j*j * (4*j*j - 1)))

    for col, (j2, m2) in enumerate(labels):
        j, m = j2 * half, m2 * half
        axial = k / (j * (j + 1))
        z[col, col], d[col, col] = m, axial * m
        row = index.get((j2, m2 + 2))
        if row is not None:
            l[row, col] = root((j-m) * (j+m+1))
            b[row, col] = axial * l[row, col]
        row = index.get((j2 - 2, m2))
        if row is not None:
            value = link(j) * root(j*j - m*m)
            d[row, col], d[col, row] = value, -value
        row = index.get((j2 - 2, m2 + 2))
        if row is not None:
            b[row, col] = link(j) * root((j-m) * (j-m-1))
        row = index.get((j2 + 2, m2 + 2))
        if row is not None:
            b[row, col] = link(j+1) * root((j+m+1) * (j+m+2))
    groups = [[i for i, (_, m2) in enumerate(labels) if m2 == m] for m in sorted({m for _, m in labels})]
    return labels, groups, l, z, b, d


def cartesian(a, af, az, b, bf, bz):
    return [(a + af + b + bf) / 2, (a - af + b - bf) / (2j), az + bz,
            (a + af - b - bf) / (2j), -(a - af - b + bf) / 2, (az - bz) / 1j]


def floating_ops(k2, shells, p, use_sparse, *, across_drivers=False):
    labels, groups, l, z, b, d = representation(k2, shells)
    x = np.pi / p
    spin = (k2 / 2 + 1j - 1) / 2
    adjoint = lambda a: a.conj().T

    def dressing(w, m):
        a = (m + 1j*w) / 2
        # sinc(i*x*y/pi) evaluates sinh(x*y)/(x*y) at y=0 as well.
        phi = lambda y: np.sinc(1j*x*y/np.pi) / np.sinc(1j*x/np.pi)
        return np.sqrt(phi(spin-a)*phi(spin+a+1))

    if use_sparse:
        order = np.concatenate(groups)
        blocks = []
        for sel in groups:
            if len(sel) == 1:
                vals, vec = np.array([d[sel[0], sel[0]].real]), np.ones((1, 1))
            elif across_drivers:
                vals, vec = linalg.eigh(d[np.ix_(sel, sel)], driver="evr")
            else:
                vals, vec = np.linalg.eigh(d[np.ix_(sel, sel)])
            blocks.append((vec * dressing(vals, labels[sel[0]][1] / 2)) @ adjoint(vec))
        undo = np.argsort(order)
        f = sparse.block_diag(blocks, format="csr")[undo, :][:, undo]
        l, z, b, d = map(sparse.csr_matrix, (l, z, b, d))
    else:
        u = np.zeros_like(d)
        coefficients = np.zeros(d.shape[0], complex)
        for sel in groups:
            vals, vec = np.linalg.eigh(d[np.ix_(sel, sel)])
            u[np.ix_(sel, sel)] = vec
            coefficients[sel] = dressing(vals, labels[sel[0]][1] / 2)
        f = (u * coefficients) @ adjoint(u)
    g = f.conj().T
    return cartesian((l+1j*b) @ f/2, f @ (adjoint(l)+1j*adjoint(b))/2, (z+1j*d)/2,
                     (l-1j*b) @ g/2, g @ (adjoint(l)-1j*adjoint(b))/2, (z-1j*d)/2)


def dense_check(exponent):
    area = 2**exponent
    errors, dims = [], []
    for k2 in (4, 1):
        args = (k2, min(exponent - 2, 17), area // 4 + 2)
        for s, d in zip(floating_ops(*args, True), floating_ops(*args, False)):
            errors.append(float(np.max(np.abs(s.toarray() - d))))
            dims.append(d.shape[0])
    return {"A": area, "compared": len(errors), "skipped": 0, "errors": errors,
            "matrix_dims": dims, "max_error": max(errors)}


def mp_cell(ctx, p):
    labels, groups, l, z, b, d = representation(1, 2, ctx)
    a = (z + 1j*d) / 2
    g = a.H
    x = ctx.pi / p
    u = ctx.zeros(len(labels))
    eig = [ctx.zero] * len(labels)
    for sel in groups:
        w, v = ctx.eighe(ctx.matrix([[d[i, j] for j in sel] for i in sel]))
        for k, i in enumerate(sel):
            eig[i] = (z[i, i] + 1j*w[k])/2
            for j, n in enumerate(sel):
                u[i, n] = v[k, j]
    spin = -ctx.mpf(1)/4 + 1j*ctx.mpf(1)/2

    def sinc_h(y):
        return (ctx.sinh(x*y)/(x*y) if y else ctx.one) * x/ctx.sinh(x)

    def spectral(values):
        return u * ctx.diag(values) * u.H

    f = spectral([ctx.sqrt(sinc_h(spin-v) * sinc_h(spin+v+1)) for v in eig])
    h = f.conjugate().T
    ea, fa = (l+1j*b)*f/2, f*(l.H+1j*b.H)/2
    eb, fb = (l-1j*b)*h/2, h*(l.H-1j*b.H)/2
    qa, qi = (spectral([ctx.exp(sign*x*v) for v in eig]) for sign in (-1, 1))
    return labels, (ea, fa, a, qa, qi), (eb, fb, g, qa.H, qi.H)


def lift(ctx, left, right, select):
    n = left[0].rows
    # Return all rows for a selected input block so compression and leakage
    # are computed from the same coproduct columns.
    columns = [(i,j) for i in select for j in select]
    ops = [ctx.zeros(n*n, len(columns)) for _ in range(6)]
    for c, (i,j) in enumerate(columns):
        for r in range(n*n):
            u,v = divmod(r,n)
            e,f,z, q, qi = left
            p,s,h, t, ti = right
            vals = [e[u,i]*q[v,j]+qi[u,i]*e[v,j], f[u,i]*q[v,j]+qi[u,i]*f[v,j],
                    z[u,i]*(v==j)+(u==i)*z[v,j], p[u,i]*t[v,j]+ti[u,i]*p[v,j],
                    s[u,i]*t[v,j]+ti[u,i]*s[v,j], h[u,i]*(v==j)+(u==i)*h[v,j]]
            for op, value in zip(ops, vals):
                op[r,c] = value
    sub = [i*n+j for i,j in columns]
    out = [i for i in range(n*n) if i not in sub]
    return ([ctx.matrix([[op[r,c] for c in range(len(sub))] for r in sub]) for op in ops],
            [ctx.matrix([[op[r,c] for c in range(len(sub))] for r in out]) for op in ops])


def norm(ctx, a):
    return max(ctx.svd_c(a, compute_uv=False))


def doublet(ctx, compact, theta):
    e,f,z = compact
    q = ctx.exp(1j*theta)
    q2 = (q*q - 1/(q*q))/(q - 1/q)
    r = ctx.sqrt(ctx.re(q2))
    s = ctx.sqrt(2)
    singlet = ctx.matrix([0, e[0,2], -e[0,1], 0])
    singlet /= ctx.norm(singlet)
    phase = (singlet[1] - singlet[2])/s
    singlet *= abs(phase)/phase
    upper = ctx.matrix([1,0,0,0])
    middle = f*upper/r
    adapted = ctx.matrix([[v[i] for v in (singlet, upper, middle, f*middle/r)] for i in range(4)])
    cg = ctx.matrix([[0,1,0,0],[1/s,0,1/s,0],[-1/s,0,1/s,0],[0,0,0,1]])
    qp = ctx.sqrt(q)
    t = ctx.matrix([[0,1,0,0],[qp/s,0,1/(qp*r),0],[-1/(qp*s),0,qp/r,0],[0,0,0,1]])
    raise_op = ctx.zeros(4)
    raise_op[1,2] = raise_op[2,3] = r
    target = tuple(t*x*t**-1 for x in (raise_op, raise_op.T, ctx.diag([0,1,0,-1])))

    def residual(change):
        return max(norm(ctx, change*x-y*change) for x,y in zip(compact,target))

    iso = t*adapted**-1
    return (norm(ctx,e*f-f*e-ctx.diag([q2,0,0,-q2])), residual(iso), residual(t*cg.T),
            norm(ctx, adapted.H * adapted - ctx.eye(4)))


def rotation(exponent):
    ctx = mp.mp.clone()
    ctx.dps = DESIGN["digits"]
    area = 2**exponent
    p = area//4+2
    x = ctx.pi/p
    _, a, b = mp_cell(ctx,p)
    cols, exits = lift(ctx,a,b,[1,0])
    e,f,z,be,bf,bz = cols
    d = (e+be,f+bf,z+bz)
    compact_out = max(norm(ctx, exits[i]+exits[i+3]) for i in range(3))
    boost_out = [norm(ctx, op) for op in cartesian(*exits)[3:]]
    comm, adapted, cg, metric = doublet(ctx,d,x)
    fixed_comm, fixed_adapted, fixed_cg, _ = doublet(ctx,d,ctx.pi/6)
    higher, high_exits = lift(ctx,a,b,[5,4,3,2])
    he,hf,hz,hbe,hbf,hbz = higher
    he,hf,hz = he+hbe,hf+hbf,hz+hbz
    target = ctx.diag([ctx.sin(2*x*hz[i,i])/ctx.sin(x) for i in range(hz.rows)])
    higher_defect = norm(ctx, he*hf-hf*he-target)
    return {
        "A": area, "p": p, "level_k": p-2, "dps": ctx.dps,
        "comm_defect": float(comm), "adapted_intertwiner_defect": float(adapted),
        "cg_intertwiner_defect": float(cg), "leakage": float(compact_out),
        "closed_form_defect": float(4*ctx.re(ctx.sinh((1+1j)*x/2)*ctx.sinh((1-1j)*x/2))),
        "k4_comm_defect": float(fixed_comm), "k4_adapted_intertwiner_defect": float(fixed_adapted),
        "k4_cg_intertwiner_defect": float(fixed_cg),
        "k4_closed_form_defect": float(2*ctx.cosh(x)-ctx.sqrt(3)),
        "adapted_metric_defect": float(metric), "boost_exits": list(map(float,boost_out)),
        "high_shell_comm": float(higher_defect),
        "high_shell_compact_exits": [float(norm(ctx, high_exits[i]+high_exits[i+3])) for i in range(3)],
        "comm_digits": ctx.nstr(comm,48), "adapted_digits": ctx.nstr(adapted,48),
    }


if __name__ == "__main__":
    start, stop = DESIGN["exponents"]
    print(json.dumps([rotation(e) for e in range(start, stop+1)], indent=2, allow_nan=False))
