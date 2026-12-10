"""Real scalar and symmetric Weyl Yukawa tensors for the benchmark Lagrangian.

Complex multiplets use alternating real and imaginary coordinates. The final
real scalar slot in every phase is an external background of value one.
"""
from collections import Counter
from functools import cached_property, lru_cache
from itertools import permutations, product
from math import factorial, sqrt

import numpy as np

from gauge_sweep import PHASES, SM_FERMIONS, SM_SCALARS, coefficients

ADJOINT_DIMS = (1, 3, 8)
ADJOINT_CASIMIR = np.array([0, 2, 3])
SCALAR_DIMS = {"H": 4, "S": 1, "P": 2, "A": 4, "B": 4}
YUKAWAS = (
    ("yt", "t", "tR", "H", "up", ()),
    ("d11", "t", "bR", "H", "down", ()),
    ("ytau", "tau", "tauR", "H", "down", ()),
    ("d12", "t", "d1R", "H", "down", ("D",)),
    ("yD2", "u", "d2R", "H", "down", ("D",)),
    ("yQ1", "q1", "tR", "H", "up", ("Q",)),
    ("yQ2", "q2", "cR", "H", "up", ("Q",)),
    ("d21", "q1", "bR", "H", "down", ("Q",)),
    ("d22", "q1", "d1R", "H", "down", ("D", "Q")),
    ("yPQ", "d1", "d1R", "P", "singlet", ("D", "P")),
    ("yPQd", "d1", "bR", "P", "singlet", ("D", "P")),
    ("yu1", "c", "cR", "A", "up", ("A",)),
    ("yn1", "mu", "nuR", "A", "up", ("A",)),
    ("yu2", "c", "cR", "B", "up", ("B",)),
    ("yn2", "mu", "nuR", "B", "up", ("B",)),
)
# (signed colour dimension, weak dimension, 6Y) for left-handed Weyl fields.
FERMIONS = {
    "t": (3, 2, 1), "u": (3, 2, 1), "c": (3, 2, 1),
    "tR": (-3, 1, -4), "cR": (-3, 1, -4), "bR": (-3, 1, 2),
    "uR": (-3, 1, -4), "sR": (-3, 1, 2), "dR": (-3, 1, 2),
    "tau": (1, 2, -3), "mu": (1, 2, -3),
    "tauR": (1, 1, 6), "nuR": (1, 1, 0),
    "d1": (3, 1, -2), "d1R": (-3, 1, 2), "d2R": (-3, 1, 2),
    "q1": (3, 2, 1), "q2": (3, 2, 1),
}


def lie_generators(n):
    """Fundamental generators with Tr(T_a T_b)=delta_ab/2."""
    if n == 1:
        return np.empty((0, 1, 1), complex)
    mats = []
    for i in range(n):
        for j in range(i+1, n):
            symmetric = np.zeros((n, n), complex)
            antisymmetric = symmetric.copy()
            symmetric[i, j] = symmetric[j, i] = 0.5
            antisymmetric[i, j], antisymmetric[j, i] = -0.5j, 0.5j
            mats.extend((symmetric, antisymmetric))
    for i in range(1, n):
        values = [1]*i+[-i]+[0]*(n-i-1)
        mats.append(np.diag(values)/sqrt(2*i*(i+1)))
    return np.array(mats)


def realify(t):
    """Realification of the anti-Hermitian infinitesimal action, divided by i."""
    action = 1j*t
    return -1j*np.stack((np.stack((action.real, -action.imag), axis=-1),
                         np.stack((action.imag, action.real), axis=-1)), axis=-3).reshape(
                             *t.shape[:-2], 2*t.shape[-2], 2*t.shape[-1])


def field_action(nc, weak, hypercharge):
    count = abs(nc)
    y = sqrt(3/5)*hypercharge/6
    u1 = np.array([np.eye(count*weak)*y], complex)
    su2 = np.kron(np.eye(count), lie_generators(2)) if weak == 2 else np.zeros((3, count, count), complex)
    if count == 3:
        su3 = lie_generators(3)
        if nc < 0:
            su3 = -su3.conj()
        su3 = np.kron(su3, np.eye(weak))
    else:
        su3 = np.zeros((8, weak, weak), complex)
    return u1, su2, su3


def scalar_ops(labels, expanded=False):
    """Polynomials as monomial dictionaries keyed by sorted component indices."""
    def times(*fs):
        result = {}
        for terms in product(*(f.items() for f in fs)):
            indices = tuple(sorted(i for k, _ in terms for i in k))
            coefficient = np.prod([v for _, v in terms])
            result[indices] = result.get(indices, 0)+coefficient
        return result

    def linear(name):
        return {(labels[name][0],): 1}

    def inner(one, two):
        out = {}
        for i, j in zip(labels[one][::2], labels[two][::2], strict=True):
            for key, val in (((i,j), 0.5), ((i+1,j+1), 0.5), ((i,j+1), 0.5j), ((i+1,j), -0.5j)):
                key = tuple(sorted(key))
                out[key] = out.get(key, 0)+val
        return out

    def conjugate(poly):
        return {k: np.conj(v) for k, v in poly.items()}

    ops = {}

    def add(name, *polys, part="real", scale=1):
        if any(p is None for p in polys):
            return
        poly = times(*polys)
        ops[name] = {t: scale*getattr(c, part) for t, c in poly.items() if getattr(c, part) != 0}

    def complex_pair(name, *terms, scale=2):
        for suffix, part in (("r", "real"), ("i", "imag")):
            add(name+suffix, *terms, part=part, scale=scale)

    h = linear("X")
    s = linear("S") if "S" in labels else None
    norms = {name: inner(name, name) for name in ("H", "P", "A", "B") if name in labels}
    if s:
        norms["S"] = {t: v/2 for t, v in times(s, s).items()}
    H, S, P, A, B = (norms.get(name) for name in ("H", "S", "P", "A", "B"))
    for name, p, q in (("lH", H, H), ("lHS", H, S), ("lS", S, S),
                       ("lPQ", P, P), ("lHPQ", H, P), ("lSPQ", S, P),
                       ("lP1", A, A), ("lHP1_3", H, A), ("lSP1", S, A), ("lPQP1", P, A),
                       ("lP2", B, B), ("lHP2_3", H, B), ("lSP2", S, B), ("lPQP2", P, B)):
        add(name, p, q)
    HA = inner("H", "A") if A else None
    HB = inner("H", "B") if B else None
    for name, c in (("lHP1_4", HA), ("lHP2_4", HB)):
        if c:
            add(name, c, conjugate(c))
    if A and B:
        AB = inner("A", "B")
        add("lP12_3", A, B)
        add("lP12_4", AB, conjugate(AB))
        complex_pair("lP12_5", AB, AB, scale=1)
        for name, field in (("lP12_6", A), ("lP12_7", B), ("lHP12_3", H),
                            ("lSP12_", S), ("lPQP12_", P)):
            complex_pair(name, field, AB)
        complex_pair("lHP12_4", conjugate(HA), HB)
        complex_pair("muSP12_", AB, s, h)
        complex_pair("m12_", AB, h, h)
    add("mu3", s, s, s, h, scale=1/6)
    for name, p in (("muHS", H), ("muSPQ", P), ("muSP1", A), ("muSP2", B)):
        add(name, p, s, h)
    for name, p in (("mH2", H), ("mS2", S), ("mP2", P), ("mP12", A), ("mP22", B)):
        add(name, p, h, h)
    add("tS", s, h, h, h)
    if expanded:
        basis = {}

        def independent(poly):
            work = dict(poly)
            for key in sorted(basis):
                if key in work:
                    c = work.pop(key)
                    for j,v in basis[key].items():
                        if j != key:
                            work[j] = work.get(j,0.0)-c*v
            work = {k:v for k,v in work.items() if abs(v)>1e-10}
            if not work:
                return False
            pivot = min(work)
            basis[pivot] = {k:v/work[pivot] for k,v in work.items()}
            return True

        for poly in ops.values():
            independent(poly)

        def include(name,*terms,part="real",scale=1):
            poly = {k:scale*getattr(v,part) for k,v in times(*terms).items() if getattr(v,part)!=0}
            if independent(poly):
                ops[name] = poly

        bilinears = list(H for H in norms.values() if H is not P and H is not S)
        doublets = [k for k in ("H","A","B") if k in labels]
        for i,u in enumerate(doublets):
            for v in doublets[i+1:]:
                uv = inner(u,v)
                bilinears += [{k:getattr(c,part) for k,c in uv.items() if getattr(c,part)!=0}
                              for part in ("real","imag")]
        for field, overlap in (("A",HA),("B",HB)):
            if overlap:
                for suffix,part in (("r","real"),("i","imag")):
                    include(f"lH3{field}_{suffix}", H, overlap, part=part, scale=2)
                    include(f"mH{field}_{suffix}", h,h,overlap,part=part,scale=2)
        for i,X in enumerate(bilinears):
            for j,Y in enumerate(bilinears[:i+1]):
                include(f"l_extra_{i}_{j}", X,Y)
            if S:
                include(f"l_extra_S_{i}", X,S)
                include(f"mu_extra_{i}", X,s,h)
            if P:
                include(f"l_extra_P_{i}", X,P)
            include(f"m_extra_{i}", X,h,h)
    return ops


class Model:
    def __init__(self, s, nd, nq, p, a, b, spurion=False):
        groups = {k for k, yes in zip(("S", "D", "Q", "P", "A", "B"), (s, nd, nq, p, a, b), strict=True) if yes}
        labels = {}
        n = 0
        for k, dim in SCALAR_DIMS.items():
            if k == "H" or k in groups:
                labels[k] = tuple(range(n, n+dim))
                n += dim
        self.ns = n
        labels["X"] = (n,)
        self.labels = labels
        self.scalar_ops = scalar_ops(labels, expanded=spurion)
        active = [row[:5] for row in YUKAWAS if set(row[-1]) <= groups]
        if spurion:
            active.append(("yc", "c", "cR", "H", "up"))
            present = {row[1:] for row in active}
            q = ["t","c","u"]+(["q1","q2"] if nq else [])
            u = ["tR","cR","uR"]
            d = ["bR","sR","dR"]+(["d1R","d2R"] if nd else [])
            for scalar in ("H","A","B"):
                if scalar not in labels:
                    continue
                for left,right,structure in ([(*pair,"up") for pair in product(q,u)]
                                            +[(*pair,"down") for pair in product(q,d)]
                                            +[(l,"nuR","up") for l in ("tau","mu")]
                                            +[(l,"tauR","down") for l in ("tau","mu")]):
                    pair = (left,right,scalar,structure)
                    if pair not in present:
                        active.append((f"Y_{scalar}_{left}_{right}",*pair))
            if "P" in labels and nd:
                for right in d:
                    pair = ("d1",right,"P","singlet")
                    if pair not in present:
                        active.append((f"Y_P_d1_{right}",*pair))
        fields = dict.fromkeys(k for row in active for k in row[1:3])
        self.y_alias = {}
        nferm = 0
        fermion_indices = {}
        for k in fields:
            nc, nw, _ = FERMIONS[k]
            size = abs(nc)*nw
            fermion_indices[k] = np.arange(nferm, nferm+size).reshape(abs(nc), nw)
            nferm += size
        self.ts = [np.zeros((d, n, n), complex) for d in ADJOINT_DIMS]
        for k in ("H", "A", "B"):
            if k not in labels:
                continue
            inds = labels[k]
            for out, mat in zip(self.ts, field_action(1, 2, 3), strict=True):
                out[:, inds[0]:inds[-1]+1, inds[0]:inds[-1]+1] = realify(mat)
        self.colour_positions = np.concatenate([ids[0] for ids in fermion_indices.values()])
        self.colour_weights = np.concatenate([np.full(ids.shape[1], ids.shape[0])
                                              for ids in fermion_indices.values()])
        self.tf = [np.zeros((d, nferm, nferm), complex) for d in ADJOINT_DIMS]
        for k, idx in fermion_indices.items():
            pos = idx.flatten()
            for out, mat in zip(self.tf, field_action(*FERMIONS[k]), strict=True):
                out[:, pos[0]:pos[-1]+1, pos[0]:pos[-1]+1] = mat
        tensors = {}
        for k, left, right, scalar, kind in active:
            x = np.zeros((n, nferm, nferm), complex)
            loc = labels[scalar]
            if kind == "singlet":
                vertices = ((0, 0, 1, -1),)
            elif kind == "up":
                vertices = ((0,1,1,1), (1,0,-1,1))
            else:
                vertices = ((0,0,1,-1), (1,1,1,-1))
            for lep, sing in zip(fermion_indices[left], fermion_indices[right], strict=True):
                for i, j, real, imag in vertices:
                    x[loc[2*j], lep[i], sing[0]] = real/sqrt(2)
                    x[loc[2*j+1], lep[i], sing[0]] = real*imag*1j/sqrt(2)
            x = x+x.transpose(0,2,1)
            if scalar in {"A", "B"} or k.startswith("Y_"):
                tensors[f"{k}_r"] = x
                tensors[f"{k}_i"] = 1j*x
                self.y_alias[(scalar,left,right)] = (f"{k}_r",f"{k}_i")
            else:
                tensors[k] = x
                if spurion:
                    tensors[f"{k}_i"] = 1j*x
                self.y_alias[(scalar,left,right)] = (k,f"{k}_i" if spurion else None)
        self.y_names = tuple(tensors)
        self.y_basis = np.stack(list(tensors.values()))
        self.y_norm = (abs(self.y_basis)**2).sum(axis=(1,2,3))
        idx = self.colour_positions
        self.y_project = (self.y_basis[:,:,idx][:,:,:,idx].conj()
                          *self.colour_weights[None,None,:,None]).reshape(len(self.y_names), -1)
        self.y_embed = self.y_basis[:,:,idx][:,:,:,idx].copy()
        self.q_names = tuple(self.scalar_ops)
        self.spurion = spurion
        if spurion:
            symmetry = scalar_ops(labels)
            field_id = {i:k for k,name in enumerate(("H","S","P","A","B")) for i in labels.get(name,())}
            self.radial_supplement = {}
            for name, polynomial in self.scalar_ops.items():
                if name not in symmetry and name.startswith("l"):
                    envelope = {}
                    for term,c in polynomial.items():
                        radial = tuple(sorted(field_id[j] for j in term))
                        envelope[radial] = envelope.get(radial,0)+abs(c)
                    self.radial_supplement[name] = envelope
        indep_tuples = sorted({t for poly in self.scalar_ops.values() for t in poly})
        tensor = np.zeros((len(self.q_names), n+1, n+1, n+1, n+1))
        for i, key in enumerate(self.q_names):
            for inds, val in self.scalar_ops[key].items():
                entry = val*np.prod([factorial(v) for v in Counter(inds).values()])
                for perm in set(permutations(inds)):
                    tensor[(i,*perm)] = entry
        self.q_basis = tensor.reshape(len(tensor), -1)
        self.ext = tuple(np.array(indep_tuples).T)
        self.ext_permuted = tuple(np.array(list(permutations(self.ext))).transpose(1,0,2))
        self.q_inverse = np.linalg.pinv(tensor[(slice(None),*self.ext)].T)
        self.b1, self.b2 = (np.asarray(t, float) for t in coefficients(nd, nq, a+b))
        self.fs = np.zeros(3)
        self.ss = np.zeros(3)
        for kind, sectors in enumerate(([*SM_FERMIONS, (3,1,1/3,2*nd), (3,2,1/6,2*nq)],
                                        [*SM_SCALARS, (1,2,1/2,a+b)])):
            for nc, nw, hyper, copies in sectors:
                cas = np.array([0.6*float(hyper)**2, 0.75 if nw == 2 else 0, 4/3 if nc == 3 else 0])
                sums = nc*nw*copies*cas/ADJOINT_DIMS
                if kind:
                    self.ss += 2*sums
                else:
                    self.fs += sums
        self.c_f = np.array([np.sum(mat @ mat, axis=0).real.diagonal() for mat in self.tf])
        self.c_s = np.array([np.sum(mat @ mat, axis=0).real.diagonal() for mat in self.ts])
        self.names = ("g1", "g2", "g3", *self.y_names, *self.q_names)

    def embed(self, x, compressed=False):
        split = len(self.y_names)+3
        basis = self.y_embed if compressed else self.y_basis
        y = np.einsum("u,uabc->abc", x[3:split], basis)
        n = self.ns+1
        quartic = (x[split:] @ self.q_basis).reshape(n,n,n,n)
        return y, quartic

    def project(self, g, y, q):
        b_y = np.einsum("uabc,abc->u", self.y_basis.conj(), y).real/self.y_norm
        b_q = self.q_inverse @ q[self.ext]
        return np.r_[g, b_y, b_q]


@lru_cache(maxsize=None)
def phase(name, spurion=False):
    nd, nq, nphi = PHASES[name]
    return Model(name != "SM", nd, nq, name == "FULL_UV", int(nphi>0), int(nphi>1), spurion)
