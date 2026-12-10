"""Two-loop tensor beta coefficients in the Weyl convention of LWX.

The external dummy leg extends the quartic tensor to the scalar relevant
operators. Internal contractions only sum propagating indices.
"""
from functools import lru_cache
from itertools import permutations
from math import pi

import numpy as np

from mv_state import ADJOINT_CASIMIR, ADJOINT_DIMS

LOOP = 16*pi*pi
PERM4 = tuple(permutations(range(4)))
dot = np.einsum


def average(tensor):
    out = np.zeros_like(tensor)
    for p in PERM4:
        out += tensor.transpose(p)
    return out/24


def fox(left, centre, right):
    """Sum left_i centre_a right_i, preserving the external index a."""
    n = centre.shape[-1]
    if len(left) < n or n > 32:
        return ((left[:, None] @ centre[None]) @ right[:, None]).sum(axis=0)
    # Collapse the repeated internal index before applying the superoperator
    # to all external scalars as one BLAS contraction.
    pair = (left.reshape(-1,n*n).T @ right.reshape(-1,n*n)).reshape(n,n,n,n)
    return (centre.reshape(-1,n*n) @ pair.transpose(1,2,0,3).reshape(n*n,n*n)).reshape(centre.shape)


def anticommutator(x, y):
    return x@y+y@x


def adjoint_product(s, t):
    seq = s[:, None] @ t[None]
    return seq + (t[:, None] @ s[None]).swapaxes(0, 1)


def mix(matrix, fields):
    return (matrix @ fields.reshape(len(fields), -1)).reshape(fields.shape)


def pad(value, n):
    out = np.zeros((n,)*value.ndim, dtype=value.dtype)
    out[(slice(0, value.shape[0]),)*value.ndim] = value
    return out


def legs(matrix, tensor):
    operator = pad(matrix, len(tensor))
    act = (operator @ tensor.reshape(len(tensor), -1)).reshape(tensor.shape)
    return act+act.transpose(1,0,2,3)+act.transpose(1,2,0,3)+act.transpose(1,2,3,0)


def trace_outer(a, b, weight):
    """Tr(A B), over all leading index combinations of arrays A and B."""
    nf = a.shape[-1]
    return (((a*weight[:, None]).reshape(-1, nf*nf)) @ b.swapaxes(-1,-2).reshape(-1,nf*nf).T).reshape(
        *a.shape[:-2],*b.shape[:-2])


@lru_cache(maxsize=None)
def pure_scalar_gauge(model):
    group = model.ts[:2]
    matrix = np.zeros((2,2,model.ns,model.ns,model.ns,model.ns))
    for i, left in enumerate(group):
        for j, right in enumerate(group):
            basis = adjoint_product(left,right)
            matrix[i,j] = 3*average(dot("ABab,ABcd->abcd",basis,basis,optimize=True).real)
    epsilon = np.zeros((3,3,3))
    for ind, sign in (((0,1,2),1),((1,2,0),1),((2,0,1),1),((2,1,0),-1),((1,0,2),-1),((0,2,1),-1)):
        epsilon[ind] = sign
    adj = adjoint_product(group[1],group[1])
    gauge_a = dot("ACE,BDE,ABab,CDcd->abcd",epsilon,epsilon,adj,adj,optimize=True).real
    return matrix, 81*average(gauge_a)


def raw_betas(model, gauge, y, L, *, dense=False, compressed=False, project_q=False):
    """Loop coefficients before factors of 16π², in external field coordinates."""
    ns, nf = y.shape[:2]
    ne = ns+1
    gp = np.square(gauge)
    casf = model.c_f
    ts = np.concatenate([t*g for t,g in zip(model.ts[:2], gauge, strict=False)])
    if dense:
        weight = np.ones(nf)
        tf = np.concatenate([t*g for t,g in zip(model.tf, gauge, strict=True)])
        pos = None
    else:
        pos = model.colour_positions
        weight = model.colour_weights
        if not compressed:
            y = y[:,pos][:,:,pos]
        casf = casf[:,pos]
        tf = np.concatenate([t[:,pos][:,:,pos]*g for t,g in zip(model.tf[:2], gauge, strict=False)])
    nf = len(weight)
    ya = y.conj()
    cs = gp @ model.c_s
    cf = gp @ casf
    f = np.diag(cf)
    S2 = np.diag(cs)
    m = y[:,None] @ ya[None]
    ma = ya[:,None] @ y[None]
    Yf = np.einsum("bbij->ij", ma)
    Yfp = Yf.conj()
    Y2 = np.einsum("abii,i->ab", m, weight).real
    Htwo = trace_outer(m,Yfp,weight).real
    Hbar = dot("acij,bcji,i->ab", m,m,weight).real
    Yg = dot("abii,i->ab", m, weight*cf).real
    g1 = gauge**3*model.b1
    g2 = gauge**3*(model.b2 @ gp - casf @ (Yfp.diagonal().real*weight) / ADJOINT_DIMS)

    t = fox(y, ya, y)
    y1 = (Yfp@y+y@Yf)/2+2*t+mix(Y2,y)-3*anticommutator(f,y)

    # LWX (35) and (36). Separate scalar, Weyl, and adjoint contractions.
    y2 = 2*fox(m.reshape(-1,nf,nf),y,(ma-ma.swapaxes(0,1)).reshape(-1,nf,nf))
    y2 -= fox(y,Yf@ya+ya@Yfp,y)
    y2 -= ((y@Yf@ya).sum(axis=0)@y+y@(ya@Yfp@y).sum(axis=0))/8
    y2 -= 2*mix(Y2,t)+mix(Hbar+1.5*Htwo,y)
    lp = L[:ns,:ns,:ns,:ns]
    ell_two = lp.reshape(ns,-1) @ lp.reshape(ns,-1).T / 6
    y2 -= 0.75*(dot("bc,bcij->ij",Y2,m)@y+y@dot("bc,cbij->ij",Y2,ma))
    y2 -= 2*dot("abcd,bcij,djk->aik",lp,m,y,optimize=True)
    y2 += 0.5*mix(ell_two,y)
    y2 += 3*anticommutator(f,t)+5*fox(y,anticommutator(f,ya),y)
    y2 -= 1.75*(f@Yfp@y+y@Yf@f)
    y2 -= ((y@f@ya).sum(axis=0)@y+y@(ya@f@y).sum(axis=0))/4
    tfc = tf.conj()
    y2 += 6*(fox(tfc,y,fox(ya,tfc,y))+fox(fox(y,tf,ya),y,tf))
    if not dense:
        # Scalars are colour singlets. Twice applying t*Y=-Yt turns
        # the colour part of Eq. (36) into a single Casimir insertion.
        color = np.diag(gp[2]*casf[2])
        y2 += 6*(color@y@Yf+Yfp@y@color)
    sy = cs[:,None,None]
    y2 += 5*mix(Yg,y)+6*(fox(y,ya,sy*y)-2*sy*t)
    y2 += 4.5*(dot("b,bbij->ij",cs,m)@y+y@dot("b,bbij->ij",cs,ma))
    matter_f = (gp**2*(-97*ADJOINT_CASIMIR/6+5*model.fs/3+11*model.ss/12)) @ casf
    matter_s = (gp**2*(49*ADJOINT_CASIMIR/4-model.fs-model.ss/4)) @ model.c_s
    y2 += anticommutator(np.diag(matter_f-1.5*cf**2), y)+6*sy*anticommutator(f,y)
    y2 += (matter_s-10.5*cs**2)[:,None,None]*y

    def select(q, sym=False):
        if project_q:
            return q[model.ext_permuted].mean(axis=0) if sym else q[model.ext]
        return average(q) if sym else q

    def select_diagonal_leg(values, q):
        if project_q:
            diag = np.pad(values, (0,1))
            return sum(diag[ix] for ix in model.ext)*q
        return legs(np.diag(values),q)

    # LWX (38) and (44). Use normalized symmetrization throughout.
    xx = L[:,:,:ns,:ns]
    adj = adjoint_product(ts,ts)
    ll = dot("abij,cdij->abcd",xx,xx,optimize=True)
    hh = 6*select(pad(trace_outer(m,m,weight).real,ne),True)
    gauge_q, gauge_a = pure_scalar_gauge(model)
    aa = select(pad(dot("i,j,ijabcd->abcd",gp[:2],gp[:2],gauge_q),ne))
    l1 = 3*select(ll,True)-4*hh+select(legs(Y2,L))-3*select_diagonal_leg(cs,select(L))+3*aa
    vertices = L[:,:ns,:ns,:ns]
    internal = dot("cegh,dfgh->cdef",vertices,vertices,optimize=True)
    l2 = select(legs(ell_two,L))/2 - 6*select(dot("abef,cdef->abcd",xx,internal,optimize=True),True)
    metric = np.einsum("abef,fg->abeg",xx,S2-Y2)
    l2 += 6*select(dot("abef,cdef->abcd",metric,xx,optimize=True),True)
    l2 -= 18*select(dot("abef,cdgh,Aeg,Afh->abcd",xx,xx,ts,ts,optimize=True).real,True)
    nn = (trace_outer(m,m,weight)+trace_outer(ma,ma,weight)).real
    scratch = np.zeros_like(L)
    scratch[:,:,:ns,:ns] = dot("abef,cedf->abcd",xx,nn,optimize=True)
    l2 += 12*select(scratch,True)
    l2 += select(legs(5*Yg-1.5*Htwo-Hbar,L))
    anti_y = dot("eaiq,ebqj->abij", m,m,optimize=True)
    anti_ya = dot("eaiq,ebqj->abij", ma,ma,optimize=True)
    turn = dot("eciq,dejq->cdij",m,m.swapaxes(-2,-1),optimize=True)
    hy = trace_outer(Yf@ma,ma,weight).real
    hby = (trace_outer(anti_y,m,weight)+trace_outer(anti_ya,ma,weight)).real
    hthree = trace_outer(m,turn,weight).real
    hf = trace_outer(f@m+y[:,None]@f@ya[None],m,weight).real
    l2 += 48*select(pad(hy+hby+hthree-hf,ne),True)+2*select_diagonal_leg(cs,hh)
    scalar_matter = (gp**2*(35*ADJOINT_CASIMIR/3-5*model.fs/3-11*model.ss/12)) @ model.c_s
    l2 += select_diagonal_leg(1.5*cs**2-scalar_matter,select(L))
    scratch.fill(0)
    scratch[:,:,:ns,:ns] = dot("abef,ABef,ABcd->abcd",xx,adj,adj,optimize=True).real
    l2 += 15*select(scratch,True)
    scratch[:,:,:ns,:ns] = dot("abef,ABce,ABdf->abcd",xx,adj,adj,optimize=True).real
    l2 += 3*select(scratch,True)

    # Scalar generators have no colour, so these two terms use only U(1)×SU(2).
    fw = tf[:4]
    BW = trace_outer(fw.conj()[:,None]@fw.conj()[None],m,weight)
    BW += trace_outer(fw[:,None]@fw[None],ma.swapaxes(0,1),weight)
    BbW = trace_outer(fw.conj()[:,None]@y[None],fw[:,None]@ya[None],weight).transpose(0,2,1,3)
    l2 += 12*select(pad(dot("ABab,ABcd->abcd",adj,10*BbW-BW,optimize=True).real,ne),True)
    gauge_combo = 161*ADJOINT_CASIMIR/6-16*model.fs/3-7*model.ss/3
    l2 += select(pad(dot("i,j,ijabcd->abcd",gp[:2]**2*gauge_combo[:2],gp[:2],gauge_q)+gp[1]**3*gauge_a,ne))
    l2 -= 7.5*select_diagonal_leg(cs,aa)

    if pos is not None and not compressed:
        def restore(values):
            expanded = np.zeros((ns,model.tf[0].shape[-1],model.tf[0].shape[-1]), complex)
            expanded[:,pos[:,None],pos] = values*weight[None,:,None]
            return expanded
        y1, y2 = restore(y1), restore(y2)
    return (g1,y1,l1),(g2,y2,l2)


def both(model, state, *, dense=False):
    fields = model.embed(state, compressed=not dense)
    coeffs = raw_betas(model,state[:3],*fields,dense=dense,compressed=not dense,project_q=True)
    if dense:
        return tuple(np.r_[g, np.einsum("uabc,abc->u", model.y_basis.conj(), y).real/model.y_norm,
                           model.q_inverse @ q] for g,y,q in coeffs)
    return tuple(np.r_[g,(model.y_project @ y.flatten()).real/model.y_norm,model.q_inverse @ q]
                 for g,y,q in coeffs)


def rhs(model, state):
    one, two = both(model,state)
    return (one+two/LOOP)/LOOP
