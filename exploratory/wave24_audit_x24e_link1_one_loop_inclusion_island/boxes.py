"""Locate archived bisection leaves, then verify independent rational enclosures."""
from fractions import Fraction as Q
from itertools import product
from math import ceil
from random import Random

import numpy as np
from flint import fmpq, fmpq_mat

from physics import EDGES, WINDOW, bare


def iadd(x, y):
    return x[0]+y[0], x[1]+y[1]


def imul(x, y):
    p = [a*b for a, b in product(x, y)]
    return min(p), max(p)


def magnitude(x):
    return max(abs(x[0]), abs(x[1]))


def locate_float(bounds, source, da, db, c0, ns):
    """Fast candidate locator. Floating values select leaves only."""
    def times(s, iv):
        x, y = s*iv[..., 0], s*iv[..., 1]
        return np.stack((np.minimum(x, y), np.maximum(x, y)), axis=-1)

    def tensor_times(x, y):
        values = np.stack([x[..., i] * y[..., j] for i,j in product((0,1), repeat=2)])
        return np.stack((values.min(axis=0), values.max(axis=0)), axis=-1)

    lo, hi, e0, e1 = bounds.T
    lm, em = (lo+hi)/2, e0+e1
    cm = c0 + lm[:,None,None]*(da.mean(axis=-1) + em[:,None,None]*db.mean(axis=-1))
    pre = np.floor(np.linalg.inv(cm)*1e12) / 1e12
    lam = np.stack((lo,hi),axis=-1)
    ell = np.stack((2*e0,2*e1),axis=-1)
    C = c0[...,None] + tensor_times(lam[:,None,None,:], da +
            tensor_times(ell[:,None,None,:], db))
    R_C = times(pre[:,:,:,None], C[:,None,:,:,:]).sum(axis=2)
    D = np.abs(np.eye(4)[None,:,:,None] - R_C).max(axis=-1)
    # D d = d - 1 before the tiny upward rounding. Use the rounded d to locate.
    d = np.ceil(np.linalg.solve(np.eye(4)-D, np.ones((len(bounds),4,1)))*1e9)/1e9
    rho = (D@d/d).max(axis=(1,2))
    S = tensor_times(lam[:,None,:], source[:,0] + tensor_times(ell[:,None,:], source[:,1]))
    rhs = ns[None,:,None]/lo[:,None,None]*np.array([-1,1])-S[...,::-1]
    v = np.abs(times(pre,rhs[:,None,:,:]).sum(axis=2)).max(axis=-1)
    M = np.linalg.solve(np.eye(4)-D, v[...,None])[...,0]
    return (d[...,0] > 0).all(axis=1) & (rho <= .25), M


def exact_leaf(bounds, source, da, db, c0, ns):
    lo, hi, e0, e1 = bounds
    lam, ell = (lo,hi), (2*e0,2*e1)
    C = [[iadd((c0[r][c],)*2,
               imul(lam, iadd(da[r][c], imul(ell, db[r][c])))) for c in range(4)] for r in range(4)]
    center = [[c0[r][c] + (lo+hi)/2*(sum(da[r][c])/2 + (e0+e1)*sum(db[r][c])/2)
               for c in range(4)] for r in range(4)]

    def mat(data):
        return fmpq_mat([[fmpq(str(x)) for x in row] for row in data])

    pre = mat(center).inv()
    R = [[Q(str(pre[r,c])) for c in range(4)] for r in range(4)]
    D = []
    v = []
    rhs = []
    for row in range(4):
        low, high = imul(lam, iadd(source[row][0], imul(ell, source[row][1])))
        rhs.append((-ns[row]/lo-high, ns[row]/lo-low))
    for i in range(4):
        line = []
        for j in range(4):
            residual = (Q(i == j),)*2
            for k in range(4):
                residual = iadd(residual, imul((-R[i][k],)*2, C[k][j]))
            line.append(magnitude(residual))
        D.append(line)
        terms = [imul((R[i][r],)*2, rhs[r]) for r in range(4)]
        v.append(magnitude(tuple(map(sum, zip(*terms)))))
    kernel = mat([[Q(i==j)-D[i][j] for j in range(4)] for i in range(4)])
    inverse = kernel.inv()
    assert all(inverse[i,j] >= 0 for i,j in product(range(4), repeat=2))
    d = [Q(str(sum(inverse[i,j] for j in range(4)))) for i in range(4)]
    assert min(d)>0
    rho = max(sum(D[i][j]*d[j] for j in range(4))/d[i] for i in range(4))
    result = inverse * mat([[x] for x in v])
    return rho, [Q(str(result[i,0])) for i in range(4)]


def check_boxes(model, ns, archived):
    source = [row[0] for row in model]
    da = [[x[0] for x in row[1:]] for row in model]
    db = [[x[1] for x in row[1:]] for row in model]
    c0 = bare()
    exact = source, da, db, c0, ns
    floats = tuple(np.asarray(x,dtype=float) for x in exact)
    rng = Random(240512)
    global_summary = []
    for index,(lower,upper) in enumerate(zip(EDGES, EDGES[1:])):
        active = [(0,1,0,1)]
        depth = 0
        leaves = []
        maxima = []
        def endpoints_grid(cell, depth):
            x,y,u,v = cell
            xden, eden = 2**((depth+1)//2), 2**(depth//2)
            return (lower+(upper-lower)*Q(x,xden), lower+(upper-lower)*Q(y,xden),
                    WINDOW[0]+(WINDOW[1]-WINDOW[0])*Q(u,eden),
                    WINDOW[0]+(WINDOW[1]-WINDOW[0])*Q(v,eden))
        while active:
            coordinates = np.asarray(active,dtype=float)
            coordinates[:, :2] *= float(upper-lower)/2**((depth+1)//2)
            coordinates[:, :2] += float(lower)
            coordinates[:, 2:] *= float(WINDOW[1]-WINDOW[0])/2**(depth//2)
            coordinates[:, 2:] += float(WINDOW[0])
            passed, widths = locate_float(coordinates, *floats)
            todo = []
            for cell, ok, width in zip(active, passed, widths):
                x,y,u,v = cell
                if ok:
                    leaves.append((cell,depth))
                    maxima.append(width)
                elif depth % 2 == 0:
                    todo.extend(((2*x,x+y,u,v),(x+y,2*y,u,v)))
                else:
                    todo.extend(((x,y,2*u,u+v),(x,y,u+v,2*v)))
            assert depth < 21
            active = todo
            depth += 1
        assert sum(Q(1, 2**dep) for _,dep in leaves) == 1
        recorded = archived[f"P{index+1}"]
        assert len(leaves) == recorded["sub_boxes"], (len(leaves),recorded["sub_boxes"])
        max_indices = np.argmax(maxima,axis=0)
        corners = []
        for lam, e in product((lower,upper), WINDOW):
            found = []
            for j,(cell,dep) in enumerate(leaves):
                x,y,u,v = cell
                if ((x==0 if lam==lower else y==2**((dep+1)//2)) and
                        (u==0 if e==WINDOW[0] else v==2**(dep//2))):
                    found.append(j)
            assert len(found)==1
            corners.extend(found)
        sampled = rng.sample(range(len(leaves)), 55)
        targets = set(sampled)|set(corners)|set(max_indices.tolist())
        evaluations = []
        for j in sorted(targets):
            bounds = endpoints_grid(*leaves[j])
            rho,m = exact_leaf(bounds,*exact)
            assert rho <= Q(1,4)
            assert all(v <= Q(w) for v,w in zip(m, recorded["half_widths"]))
            evaluations.append({"leaf": j, "bounds": list(map(str,bounds)),
                                "rho": float(rho), "widths": list(map(float,m))})
        assert [ceil(evaluations[sorted(targets).index(j)]["widths"][k])
                for k,j in enumerate(max_indices)] == list(map(int, recorded["half_widths"]))
        global_summary.append({"leaf_count":len(leaves),"random_count":len(sampled),
                               "corner_indices":corners,"max_indices":max_indices.tolist(),
                               "evaluations":evaluations,"normalized_area":"1",
                               "widths":recorded["half_widths"]})
    return global_summary
