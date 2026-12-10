"""Independent Page protocol, using tensor contractions and a changed emission order."""
from functools import reduce

import numpy as np
from scipy import linalg

from horizon import dressed


def adj(a):
    return a.conj().T


def kron(*items):
    return reduce(np.kron,items)


def operators(w, area, level):
    p = int(area//4)+2
    _, (lx, _, lz, _, _, kz) = dressed(1,1,[p])
    lam, vec = linalg.eigh((kz@kz+lz@lz)/2)
    vec = vec[:,:4].copy()
    for j in (0,2):
        part = vec[:,j:j+2]
        axes = part@linalg.eigh(adj(part)@lz@part)[1]
        piv = axes[np.argmax(abs(axes),axis=0),np.arange(2)]
        vec[:,j:j+2] = axes*piv.conj()/abs(piv)
    b = np.diag((lam[:4]-lam[0])*np.sqrt(292/w)
                +.85*np.array([1.25245189,3.64928796,6.42187340,9.51420685]))
    x = adj(vec)@lx@vec
    x = (x + adj(x))/2
    v = np.exp(.5j*np.pi/(level+2))
    r = np.sqrt(2*np.cos(np.pi/(level+2)))
    t = np.array([[0,1,0,0],[v/np.sqrt(2),0,1/(v*r),0],
                  [-1/(v*np.sqrt(2)),0,v/r,0],[0,0,0,1]],complex)
    # The polar factor of T equals (T T^dagger)^(-1/2) T.
    singlet = linalg.polar(t)[0][:,0]
    proj = np.outer(singlet,singlet.conj())
    i = np.eye(4)
    z = np.diag([1,-1,1,-1])
    clock = np.diag(np.ones(3),1)
    clock += clock.T.copy()
    shift = np.roll(i,1,axis=1)+np.roll(i,-1,axis=1)
    q = np.diag(np.sqrt([1,2,3]),1)
    q += q.T.copy()
    e = np.array([.99142672,2.87853594,5.14268110,7.68941235])
    wby = q/2+np.diag((e-e[0])/4)
    rng = np.random.default_rng(20261209+w)
    mix = rng.normal(size=(256,256))+1j*rng.normal(size=(256,256))
    base = (kron(np.diag(e),i,i,i)+kron(i,i,b,i)+1.6*kron(i,i-proj,i,i)
            +.7*kron(i,i,i,np.diag(np.arange(4)))+.55*kron(q,shift,i,i)
            +.37*kron(wby,proj,i,clock)+1.8*(mix+adj(mix))/32)
    def perturb(cell):
        return .48*kron(i,z,cell,i)+.42*kron(i,i,cell,clock)+.31*kron(q,i,b/4,z)
    state = kron([.6,.7,.35,.15],singlet,[.5,.75,.4,.15],
                 np.arange(4)**2*np.exp(-np.arange(4)/2))
    return base,perturb,x,b,state/np.linalg.norm(state)


def unitaries(h):
    output = []
    for step in range(8):
        d = 256 >> step
        vals, vec = np.linalg.eigh(h[:d,:d])
        output.append((vec*np.exp(-18j*(vals-vals[0])))@adj(vec))
    return output


def rotate_left(mat, u):
    return np.einsum("uv,ivaj->iuaj",u,mat.reshape(16,4,4,-1)).reshape(mat.shape)


def rotate_right(mat, u):
    return rotate_left(mat.T,u).T


def trajectory(gates, state, order, u=None):
    psi = np.zeros((256,256),complex)
    psi[:,0] = state
    if u is not None:
        psi = rotate_right(rotate_left(psi,u),u)
    for step, (gate, emitted) in enumerate(zip(gates,order)):
        if u is None:
            d = 256 >> step
            psi[:d,:] = gate@psi[:d,:]
            psi = np.swapaxes(psi.reshape((2,)*16),emitted,8+emitted).reshape(256,256).copy()
        else:
            # Rotate the active projector along with the unitary on its range.
            unrotated = rotate_left(psi,adj(u))
            d = 256 >> step
            unrotated[:d,:] = gate@unrotated[:d,:]
            psi = rotate_left(unrotated,u)
            # Use the conjugated emission map on both subsystems.
            unrotated = rotate_right(rotate_left(psi,adj(u)),adj(u))
            swapped = np.swapaxes(unrotated.reshape((2,)*16),emitted,8+emitted).reshape(256,256)
            psi = rotate_right(rotate_left(swapped,u),u)
        yield psi


def metrics(psi):
    prob = linalg.svdvals(psi,check_finite=False)**2
    prob /= prob.sum()
    active = prob[prob>1e-15]
    active /= active.sum()
    return prob,float(-np.log(prob@prob)),float(-2*(active@np.log(active))),psi.T@psi.conj()


def paired(first, second):
    rows = []
    for pf, pa in zip(first,second):
        f, a = metrics(pf),metrics(pa)
        distance = np.sum(abs(linalg.eigvalsh(f[-1]-a[-1],check_finite=False)))
        rows.append((f,a,float(distance)))
    return rows


def unitary(rng):
    mat = rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
    q,r = np.linalg.qr(mat)
    return q*(r.diagonal()/abs(r.diagonal()))


def configuration(w, area, level, count, seed):
    base,perturb,x,b,state = operators(w,area,level)
    full,control = unitaries(base+perturb(x)),unitaries(base)
    order = list(range(8))
    alternate = [1,0,*range(2,8)]
    baseline = paired(trajectory(full,state,order),trajectory(control,state,order))
    altered = paired(trajectory(full,state,alternate),trajectory(control,state,alternate))
    spreads = np.zeros(4)
    commutators,ma,td = [],[],[]
    rng = np.random.default_rng(seed)
    for _ in range(count):
        u = linalg.block_diag(unitary(rng),unitary(rng))
        vals = paired(trajectory(full,state,order,u),trajectory(control,state,order,u))
        for cur,ref in zip(vals,baseline):
            for a,v in zip(cur[:2],ref[:2]):
                spreads[:3] = np.maximum(spreads[:3],[np.max(abs(a[i]-v[i])) for i in range(3)])
            spreads[3] = max(spreads[3],abs(cur[2]-ref[2]))
        lx = u@x@adj(u)
        commutators.append(float(linalg.norm(u@b-b@u)))
        step7 = next(p for i,p in enumerate(trajectory(unitaries(base+perturb(lx)),state,order)) if i==6)
        ma.append(metrics(step7)[2]-baseline[6][1][2])
        td.append(float(np.sum(abs(linalg.eigvalsh(metrics(step7)[3]-baseline[6][1][3])))))
    def step7(vals):
        f,a,d = vals[6]
        return {"full_mi":f[2],"ablation_mi":f[2]-a[2],"trace_norm":d}
    return {"W":w,"level":level,"rotations":count,
            "spreads":dict(zip(("spectrum","renyi2","mutual_info","trace_distance"),spreads.tolist())),
            "original_step7":step7(baseline),"alternate_step7":step7(altered),
            "min_trace":min(v[2] for v in baseline),
            "max_r2_ablation":max(abs(f[1]-a[1]) for f,a,d in baseline),
            "max_mi_ablation":max(abs(f[2]-a[2]) for f,a,d in baseline),
            "lx_only_mi_range":[min(ma),max(ma)],"lx_only_trace_range":[min(td),max(td)],
            "fixed_b_commutator_range":[min(commutators),max(commutators)]}


def run(count=128):
    rows = [configuration(w,a,k,count,530221+w+k)
            for w,a in ((292,66553.85410534262),(411,93676.82889484867))
            for k in (int(a//4),4)]
    return {"rows":rows,"configs_checked":len(rows),"rotations_per_config":count,
            "total_rotated_pairs":len(rows)*count,
            "raw_step7_all_flip_sign":all(r["lx_only_mi_range"][0]<0<r["lx_only_mi_range"][1] for r in rows),
            "min_trace_distance_ablation":min(r["min_trace"] for r in rows),
            "min_renyi2_ablation":min(r["max_r2_ablation"] for r in rows),
            "min_mutual_info_ablation":min(r["max_mi_ablation"] for r in rows),
            "max_spreads":{k:max(r["spreads"][k] for r in rows) for k in rows[0]["spreads"]}}
