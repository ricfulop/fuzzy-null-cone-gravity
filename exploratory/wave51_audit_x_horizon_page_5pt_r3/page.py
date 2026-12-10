"""Eight-emission Page experiment with controlled rotations of degenerate cells."""
import json
from functools import reduce

import numpy as np
from scipy import linalg

from cavity import DESIGN, floating_ops

E = np.array([0.99142672, 2.87853594, 5.14268110, 7.68941235])
B = np.array([1.25245189, 3.64928796, 6.42187340, 9.51420685])
I = np.eye(4)
Z = np.diag([1., -1., 1., -1.])
CLOCK = np.diag(np.ones(3), 1) + np.diag(np.ones(3), -1)
SHIFT = np.roll(I, 1, axis=1) + np.roll(I, -1, axis=1)
Q = np.diag(np.sqrt([1., 2., 3.]), 1) + np.diag(np.sqrt([1., 2., 3.]), -1)
W_BY = Q/2 + np.diag((E-E[0])/4)


def tensor(*items):
    return reduce(np.kron, items)


def cell(w, area):
    p = max(34, int(area//4)+2)
    lx, _, lz, _, _, kz = floating_ops(1, 1, p, False)
    raw = (kz @ kz + lz @ lz)/2
    h = (raw + raw.conj().T)/2
    values, vectors = linalg.eigh(h)
    canonical = vectors[:, :4].copy()
    for start in (0, 2):
        v = canonical[:, start:start+2]
        _, directions = linalg.eigh(v.conj().T @ lz @ v)
        v = v @ directions
        pivots = v[np.argmax(abs(v), axis=0), np.arange(2)]
        canonical[:, start:start+2] = v * (pivots.conj()/abs(pivots))
    energies = (values[:4]-values[0])*np.sqrt(292/w) + .85*B
    return p, energies, lx, vectors[:, :4], canonical, values[:4]


def su2(rng):
    a,b,c,d = rng.normal(size=4)
    a,b,c,d = np.array([a,b,c,d])/np.linalg.norm([a,b,c,d])
    return np.array([[a+1j*b,c+1j*d],[-c+1j*d,a-1j*b]])


def page_pair(weight, level, energies, lx, basis):
    theta = np.pi/(level+2)
    v = np.exp(1j*theta/2)
    root = np.sqrt(2*np.cos(theta))
    t = np.array([[0,1,0,0],[v/np.sqrt(2),0,1/(v*root),0],
                  [-1/(v*np.sqrt(2)),0,v/root,0],[0,0,0,1]], complex)
    tinv = np.linalg.inv(t)
    g = tinv.conj().T @ tinv
    val, vec = linalg.eigh(g)
    ghalf = (vec * np.sqrt(val)) @ vec.conj().T
    singlet = ghalf @ t[:,0]
    projector = np.outer(singlet, singlet.conj())
    local = basis.conj().T @ lx @ basis
    local = (local+local.conj().T)/2
    hcell = np.diag(energies)
    h = (tensor(np.diag(E),I,I,I) + tensor(I,I,hcell,I)
         + 1.6*tensor(I,I-projector,I,I) + .7*tensor(I,I,I,np.diag(np.arange(4)))
         + .55*tensor(Q,SHIFT,I,I) + .37*tensor(W_BY,projector,I,CLOCK))
    cross = .48*tensor(I,Z,local,I) + .42*tensor(I,I,local,CLOCK) + .31*tensor(Q,I,hcell/4,Z)
    rng = np.random.default_rng(20261209 + weight)
    mix = rng.normal(size=(256,256)) + 1j*rng.normal(size=(256,256))
    h = h + 1.8*(mix+mix.conj().T)/32
    # The source clock is the pinned q^4 exp(-q) clock restricted to q=0..3.
    clock_weights = np.arange(4,dtype=float)**4 * np.exp(-np.arange(4,dtype=float))
    clock = np.sqrt(clock_weights)
    state = tensor(np.array([.6,.7,.35,.15]),singlet,np.array([.5,.75,.4,.15]),clock)
    state /= np.linalg.norm(state)

    def trajectory(generator):
        psi = np.zeros((256,256), complex)
        psi[:,0] = state
        curve = [0.]
        error = 0.
        for m in range(8):
            dim = 256 >> m
            eig, vec = linalg.eigh(generator[:dim,:dim])
            psi[:dim,:] = (vec * np.exp(-18j*(eig-eig[0]))) @ (vec.conj().T @ psi[:dim,:])
            psi = np.swapaxes(psi.reshape((2,)*16),m,8+m).reshape(256,256)
            prob = linalg.svdvals(psi)**2
            error = max(error, abs(prob.sum()-1))
            prob = prob[prob>1e-15]
            prob /= prob.sum()
            curve.append(float(-np.dot(prob,np.log(prob))))
        return curve, float(error)

    full, ferr = trajectory(h+cross)
    control, cerr = trajectory(h)
    delta = np.subtract(full,control)
    return {"full":full,"control":control,"signal":float(max(abs(delta))),
            "step7_delta":float(delta[7]),"norm_error":max(ferr,cerr),
            "hamiltonian_delta":float(linalg.norm(cross,2))}


def run():
    rows = []
    rng = np.random.default_rng(DESIGN["page_seed"])
    rotations = [[su2(rng), su2(rng)] for _ in range(DESIGN["page_rotations"])]
    for w,area in ((292,66553.85410534262),(411,93676.82889484867)):
        p, energies, lx, lapack, canonical, values = cell(w,area)
        for level in (p-2,4):
            bases = [canonical @ linalg.block_diag(*pair) for pair in rotations]
            rows.append({
                "W":w, "level_k":level, "raw_cell_eigenvalues":values.tolist(),
                "label_split_after_BY":np.diff(energies)[[0,2]].tolist(),
                "lapack":page_pair(w,level,energies,lx,lapack),
                "canonical":page_pair(w,level,energies,lx,canonical),
                "rotated":[page_pair(w,level,energies,lx,u) for u in bases],
            })
    return rows


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
