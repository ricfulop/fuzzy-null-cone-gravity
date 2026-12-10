"""Principal-series operators with three binary64 solvers and a 60-digit eighe reference."""
import mpmath as mp
import numpy as np
from scipy import linalg, sparse


def representation(twice_k, shells, ctx):
    labels = [(j, m) for j in range(twice_k, twice_k + 2 * shells + 1, 2)
              for m in range(-j, j + 1, 2)]
    lookup = {label: i for i, label in enumerate(labels)}
    groups = [[i for i, (_, mj) in enumerate(labels) if m == mj]
              for m in sorted({mj for _, mj in labels})]
    matrices = [{} for _ in range(4)]
    raising, axial, boost_raise, boost_axial = matrices
    k = ctx.mpf(twice_k) / 2

    def link(j):
        return ctx.j * ctx.sqrt((j**2 - k**2) * (j**2 + 1) / (j**2 * (4*j**2 - 1)))

    for col, (jj, mm) in enumerate(labels):
        j, m = ctx.mpf(jj) / 2, ctx.mpf(mm) / 2
        scale = k / (j*(j+1))
        axial[col, col] = m
        boost_axial[col, col] = scale*m
        for j_dest, sign in ((jj-2, -1), (jj+2, 1)):
            if (j_dest, mm+2) in lookup:
                amp = (link(j)*ctx.sqrt((j-m)*(j-m-1)) if sign == -1
                       else link(j+1)*ctx.sqrt((j+m+1)*(j+m+2)))
                boost_raise[lookup[j_dest, mm+2], col] = amp
        if (jj, mm+2) in lookup:
            row = lookup[jj, mm+2]
            val = ctx.sqrt((j-m)*(j+m+1))
            raising[row, col] = val
            boost_raise[row, col] = scale*val
        if (jj-2, mm) in lookup:
            row = lookup[jj-2, mm]
            val = link(j)*ctx.sqrt(j*j-m*m)
            boost_axial[row, col], boost_axial[col, row] = val, val.conjugate()
    return labels, groups, matrices


def maxentry(matrix):
    return float(np.max(np.abs(matrix)))


def cartesian(a, af, az, b, bf, bz):
    return ((a+af+b+bf)/2, (a-af+b-bf)/(2j), az+bz,
            (a+af-b-bf)/(2j), -(a-af-b+bf)/2, (az-bz)/1j)


def generators(matrices, dressing, perturbation=False):
    l, z, b, d = map(sparse.csr_matrix, matrices)
    f = sparse.csr_matrix(dressing)
    g = f.conj().T
    if perturbation:
        z = d = sparse.csr_matrix(z.shape, dtype=complex)
    return tuple(op.toarray() for op in cartesian(
        (l+1j*b)@f/2, f@(l.conj().T+1j*b.conj().T)/2, (z+1j*d)/2,
        (l-1j*b)@g/2, g@(l.conj().T-1j*b.conj().T)/2, (z-1j*d)/2))


def reference_generators(entries, blocks, n, ctx, perturbation):
    l,z,b,d = entries
    dressing = {}
    for group, block in blocks:
        for i, row in enumerate(group):
            for j, col in enumerate(group):
                dressing[row,col] = block[i,j] + int(not perturbation and i==j)

    def combine(x,y,scale):
        return {key:x.get(key,0)+scale*y.get(key,0) for key in x.keys()|y.keys()}

    def adjoint(x):
        return {(j,i):v.conjugate() for (i,j),v in x.items()}

    def product(x,y):
        by_row = {}
        for (r,c),v in y.items():
            by_row.setdefault(r,[]).append((c,v))
        result = {}
        for (i,k),v in x.items():
            for j,w in by_row.get(k,[]):
                result[i,j] = result.get((i,j),0)+v*w
        return result

    plus = combine(l,b,ctx.j)
    minus = combine(l,b,-ctx.j)
    reverse = adjoint(dressing)
    a = product(plus,dressing)
    af = product(dressing,adjoint(minus))
    c = product(minus,reverse)
    cf = product(reverse,adjoint(plus))
    ax = {} if perturbation else combine(z,d,ctx.j)
    cx = {} if perturbation else combine(z,d,-ctx.j)
    out = np.zeros((6,n,n),complex)
    for i,j in a.keys()|af.keys()|c.keys()|cf.keys()|ax.keys()|cx.keys():
        ap,am,cp,cm,az,cz = (op.get((i,j),0)/2 for op in (a,af,c,cf,ax,cx))
        out[:,i,j] = [complex(v) for v in cartesian(ap,am,az,cp,cm,cz)]
    return out


def dressed(twice_k, shells, levels):
    ctx = mp.mp.clone()
    ctx.dps = 60
    labels, groups, entries = representation(twice_k, shells, ctx)
    n = len(labels)
    mats = [np.zeros((n,n), complex) for _ in entries]
    for matrix, data in zip(mats, entries):
        for ij, value in data.items():
            matrix[ij] = complex(value)
    cache = []
    max_residual = ctx.zero
    gaps = []
    for group in groups:
        exact = ctx.matrix([[entries[-1].get((i,j), 0) for j in group] for i in group])
        eigen, vectors = ctx.eighe(exact)
        residual = exact*vectors - vectors*ctx.diag(eigen)
        max_residual = max(max_residual, *(abs(a) for a in residual))
        gaps.extend(float(eigen[i]-eigen[i-1]) for i in range(1,len(group)))
        cache.append((group, eigen, vectors))
    spin = (ctx.mpf(twice_k)/2 + ctx.j - 1)/2

    def exact_coeff(w, m, x):
        a = (m + ctx.j*w)/2
        def phi(y):
            return (ctx.sinh(x*y)/(x*y) if y else 1)*x/ctx.sinh(x)
        return ctx.sqrt(phi(spin-a)*phi(spin+a+1))-1

    rows = []
    for level in levels:
        x = ctx.pi/level
        f_ref = np.zeros((n,n),complex)
        f_full = [np.zeros((n,n),complex) for _ in range(3)]
        f_delta = [np.zeros((n,n),complex) for _ in range(3)]
        f_raw = [np.zeros((n,n),complex) for _ in range(3)]
        exact_blocks = []
        unit = 0.0
        branch = complex(spin)
        x64 = float(x)
        for group, eigen, vectors in cache:
            ix = np.ix_(group,group)
            m = ctx.mpf(labels[group[0]][1])/2
            ref = vectors*ctx.diag([exact_coeff(w,m,x) for w in eigen])*vectors.H
            exact_blocks.append((group,ref))
            f_ref[ix] = np.array([[complex(ref[i,j]) for j in range(len(group))]
                                  for i in range(len(group))])
            block = mats[-1][ix]
            for di, driver in enumerate(("evr","evd","evx")):
                w, v = np.linalg.eigh(block) if driver == "evd" else linalg.eigh(block, driver=driver)
                a = (float(m)+1j*w)/2
                coeff = np.sqrt(np.sinc(1j*x64*(branch-a)/np.pi) *
                                np.sinc(1j*x64*(branch+a+1)/np.pi)) / np.sinc(1j*x64/np.pi)
                f_raw[di][ix] = (v*coeff)@v.conj().T
                u, _, vh = linalg.svd(v, lapack_driver="gesvd")
                v = u@vh
                piv = v[np.argmax(abs(v),axis=0),np.arange(len(group))]
                v *= piv.conj()/abs(piv)
                unit = max(unit,maxentry(v.conj().T@v-np.eye(len(group))))
                w = np.sum(v.conj()*(block@v),axis=0).real
                a = (float(m)+1j*w)/2
                def log_sinhc(t):
                    q = (x64*t)**2
                    return q*(1/6+q*(-1/180+q*(1/2835-q/37800)))
                log_f = (log_sinhc(branch-a)+log_sinhc(branch+a+1))/2-log_sinhc(1)
                delta = (v*np.expm1(log_f))@v.conj().T
                f_delta[di][ix] = delta
                f_full[di][ix] = np.eye(len(group)) + delta
        ref_full = reference_generators(entries,exact_blocks,n,ctx,False)
        ref_delta = reference_generators(entries,exact_blocks,n,ctx,True)
        full = [generators(mats,f) for f in f_full]
        delt = [generators(mats,f,True) for f in f_delta]
        raw = [generators(mats,f) for f in f_raw]
        def dist(a,b):
            return max(maxentry(p-q) for p,q in zip(a,b))
        def rel(a,b):
            return max(maxentry(p-q)/maxentry(q) for p,q in zip(a,b) if maxentry(q)>0)
        rows.append({"dimension":n,"area":4*(level-2),"compared":6,
                     "raw_cross":dist(raw[0],raw[1]),"evr_evd":dist(full[0],full[1]),
                     "evr_evx":dist(full[0],full[2]),
                     "delta_cross":max(dist(delt[0],delt[i]) for i in (1,2)),
                     "delta_rel60":max(rel(v,ref_delta) for v in delt),
                     "relative60":max(rel(v,ref_full) for v in full),
                     "dressing_abs60":max(maxentry(f-f_ref) for f in f_delta),
                     "unitarity":unit,"reference_eigen_residual":float(max_residual),
                     "min_block_gap":min(gaps),
                     "hermitian_defect":max(maxentry(v-v.conj().T) for suite in full for v in suite)})
    return rows, ref_full


def run():
    rows = [row for k in (4,1) for row in dressed(k,17,[2**19+2,2**20+2])[0]]
    return {"rows":rows,"areas_checked":[2**21,2**22],"dims_checked":[396,342],
            "matrices_compared":24,"skipped":0,"mpmath_dps":60,
            "raw_max_evr_vs_evd":max(r["raw_cross"] for r in rows),
            "unified_max_evr_vs_evd":max(r["evr_evd"] for r in rows),
            "unified_max_evr_vs_evx":max(r["evr_evx"] for r in rows),
            "unified_max_rel_vs_mp60":max(r["relative60"] for r in rows),
            "dressing_max_abs_vs_mp60":max(r["dressing_abs60"] for r in rows),
            "max_svd_unitarity_defect":max(r["unitarity"] for r in rows),
            "mp60_max_eigen_residual":max(r["reference_eigen_residual"] for r in rows)}
