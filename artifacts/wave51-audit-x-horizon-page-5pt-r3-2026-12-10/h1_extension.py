"""Resolve the higher-shell compressed compact module by its weight spaces."""
import json

import mpmath

from cavity import DESIGN, lift, mp_cell, norm


def shell(exponent):
    ctx = mpmath.mp.clone()
    ctx.dps = DESIGN["digits"]
    area = 2**exponent
    p = area//4+2
    angle = ctx.pi/p
    _,q1,q2 = mp_cell(ctx,p)
    ops,exits = lift(ctx,q1,q2,[5,4,3,2])
    e,f,z = [ops[i]+ops[i+3] for i in range(3)]
    weights = [int(ctx.nint(z[i,i].real)) for i in range(z.rows)]
    new = []
    for j in range(4):
        source = [i for i,w in enumerate(weights) if w==j]
        dest = [i for i,w in enumerate(weights) if w==j+1]
        if dest:
            e_j = ctx.matrix([[e[k,i] for i in source] for k in dest])
            _,_,vh = ctx.svd_c(e_j,full_matrices=True)
            high = ctx.matrix([vh[vh.rows-1,i].conjugate() for i in range(vh.cols)])
        else:
            high = ctx.matrix([1])
        v = ctx.zeros(16,1)
        for k,i in enumerate(source):
            v[i] = high[k]
        new.append((j,j,v))
        for m in range(j,-j,-1):
            c = ctx.sqrt(ctx.sin((j+m)*angle)*ctx.sin((j-m+1)*angle))/ctx.sin(angle)
            v = f*v/c
            new.append((j,m-1,v))
    transform = ctx.matrix([[v[i] for _,_,v in new] for i in range(16)])
    inverse = transform**-1
    target_z = ctx.diag([m for _,m,_ in new])
    target_e = ctx.zeros(16)
    for i,(j,m,_) in enumerate(new[:-1]):
        if m>-j:
            target_e[i,i+1] = ctx.sqrt(ctx.sin((j+m)*angle)*ctx.sin((j-m+1)*angle))/ctx.sin(angle)
    errors = [float(norm(ctx,inverse*x*transform-y)) for x,y in ((e,target_e),(f,target_e.T),(z,target_z))]
    return {"A":area,"projected_defects":errors,
            "condition":float(norm(ctx,transform)*norm(ctx,inverse)),
            "orthogonality_defect":float(norm(ctx,transform.H*transform-ctx.eye(16))),
            "compact_raising_exit":float(norm(ctx,exits[0]+exits[3])),
            "compact_lowering_exit":float(norm(ctx,exits[1]+exits[4]))}


if __name__=="__main__":
    lo,hi = DESIGN["exponents"]
    print(json.dumps([shell(e) for e in range(lo,hi+1)],indent=2,allow_nan=False))
