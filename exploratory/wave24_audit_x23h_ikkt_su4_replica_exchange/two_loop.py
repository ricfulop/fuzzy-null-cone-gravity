"""Deterministic Gaussian contractions on the local irreducible gauge slice.

Work at Omega=1 in the rescaled variable Y=X/Omega. The Gaussian coordinate
z has unit covariance and Y=Y0+Omega**(-2) E z for a whitened slice E.
This is the full complex Pfaffian expansion, not a phase-quenched estimate.
"""
from jobs import wait_for_load

import numpy as np

from sampler import Model, spin_matrices, weyl


def coefficient(n):
    m = Model(n, 1.)
    d = m.d
    y = np.zeros((10, d))
    y[:3] = (3 / 8) * np.einsum('aij,mji->ma', m.basis, spin_matrices(n)).real

    def bg(x):
        return m.boson(x, (x @ m.flat).reshape(10, d, d))[1]

    def tangent(x):
        return np.einsum('abc,ic->iba', m.structure, x).reshape(10*d, d)

    t = tangent(y)
    u, s, _ = np.linalg.svd(t, full_matrices=True)
    assert min(s) > .1
    normal, orbit = u[:, d:], u[:, :d]
    hess = []
    for axis in normal.T.reshape(-1, 10, d):
        first = bg(y + .25*axis) - bg(y - .25*axis)
        second = bg(y + .5*axis) - bg(y - .5*axis)
        hess.append(((8*first-second)/3).ravel())
    h = normal.T @ np.array(hess).T
    assert np.max(np.abs(h - h.T)) < 1e-12 and np.max(np.abs(bg(y))) < 1e-12
    lam, vec = np.linalg.eigh((h+h.T)/2)
    assert min(lam) > 0
    e = ((normal @ vec) / np.sqrt(lam)).T.reshape(-1, 10, d)

    # Both Hessians at the saddle respect SO(3) vs SO(7); diagonalize each
    # observable's Gaussian quadratic form so Stein's lemma only needs d_i^2.
    q = e[:, 3:].reshape(len(e), -1)
    weights, rotation = np.linalg.eigh(q @ q.T / 7)
    e = (rotation.T @ e.reshape(len(e), -1)).reshape(e.shape)
    indices = np.flatnonzero(weights > 1e-12)
    assert len(indices) == 7*d

    # [x_i,x_j] is represented in real -i commutator coordinates. For spatial
    # pairs i<j, S4 = sum bracket^2 / 2. B is bilinear in fluctuation axes.
    axes = (e @ m.flat).reshape(len(e), 10, d, d)
    saddle = (y @ m.flat).reshape(10, d, d)
    cubic = np.zeros((len(e),)*3)
    quartic_second = np.zeros(len(e))
    quartic_wick = np.zeros((len(e), len(e)))
    for a in range(10):
        for b in range(a + 1, 10):
            # In row-vector notation the first term is [e_a,y_b]=-[y_b,e_a].
            linear = -e[:, a] @ saddle[b].T + e[:, b] @ saddle[a].T
            bilinear = np.einsum('iab,jb->ija', axes[:, a], e[:, b])
            pair = (bilinear + bilinear.swapaxes(0, 1)) / 2
            lq = (linear @ pair.reshape(len(e)**2, d).T).reshape(cubic.shape)
            cubic += 2 * (lq + lq.transpose(1, 2, 0) + lq.transpose(2, 0, 1))
            diagonal = np.einsum('iia->ia', pair)
            quartic_second += 4*np.sum(pair**2, axis=(1, 2)) + 2*(diagonal @ diagonal.sum(axis=0))
            quartic_wick += diagonal @ diagonal.T + 2*np.sum(pair**2, axis=2)

    # The cubic Myers term contributes -Omega*x_1 dot [x_2,x_3].
    myers = np.einsum('ia,jab,kb->ijk', e[:, 0], axes[:, 1], e[:, 2], optimize=True)
    cubic -= sum(myers.transpose(p) for p in ((0, 1, 2), (0, 2, 1), (1, 0, 2),
                                             (1, 2, 0), (2, 0, 1), (2, 1, 0)))
    rng = np.random.default_rng(8)
    z = rng.normal(size=len(e))
    delta = (z @ e.reshape(len(e), -1)).reshape(y.shape)
    sb3 = (np.sum((bg(y+delta)+bg(y-delta)-2*bg(y))*delta) / 6)
    assert np.isclose(sb3, np.einsum('ijk,i,j,k', cubic, z, z, z)/6, atol=1e-10)

    inverse = m.evaluate(y)[3]
    fpinv = np.linalg.inv(orbit.T @ t)
    fermion_linear = np.empty(len(e), complex)
    fermion_second = np.zeros(len(e), complex)
    ghost_linear, ghost_second = np.empty(len(e)), np.zeros(len(e))
    gamma = weyl()
    for i, ad in enumerate(axes):
        dm = np.einsum('mpq,mab->paqb', -1j*gamma, ad, optimize=True).reshape(16*d, 16*d)
        pf = inverse @ dm
        fp = fpinv @ (orbit.T @ tangent(e[i]))
        fermion_linear[i] = np.trace(pf) / 2
        ghost_linear[i] = np.trace(fp)
        if weights[i] > 1e-12:
            fermion_second[i] = -np.einsum('ij,ji->', pf, pf) / 2
            ghost_second[i] = -np.einsum('ij,ji->', fp, fp)
    v = np.einsum('ijj->i', cubic)
    shifted = fermion_linear + ghost_linear - v/2
    cubic_second = (shifted**2 + np.sum(cubic**2, axis=(1, 2))/2
                    - np.einsum('iik,k->i', cubic, shifted))
    terms = [-quartic_second, fermion_second, ghost_second, cubic_second]
    contractions = [np.dot(weights[indices], term[indices]) for term in terms]
    assert max(abs(x.imag) for x in contractions) < 1e-8
    c2, c6 = weights[indices].sum(), sum(x.real for x in contractions)
    mode_sum = sum(64*(2*j+1)/(9*j*(j+1)+2) for j in range(1, n))
    assert np.isclose(c2, mode_sum, atol=1e-10)

    # Independent contraction of the same vertices: add J*Q to the Gaussian
    # exponent, differentiate the connected vacuum coefficient in that measure.
    q_weights = np.maximum(weights, 0.)
    square = cubic**2
    self_contractions = np.einsum('ijj->ij', cubic)

    def vacuum(j):
        v = 1/(1+2*j*q_weights)
        linear = fermion_linear + ghost_linear - self_contractions @ v / 2
        normal_cubic = np.einsum('ijk,i,j,k', square, v, v, v, optimize=True)/12
        return (-v @ quartic_wick @ v / 2 + (fermion_second+ghost_second) @ v / 2
                + (linear**2) @ v / 2 + normal_cubic).real

    j = 1e-5
    source_derivative = float(-(vacuum(j)-vacuum(-j))/(2*j))
    assert np.isclose(source_derivative, c6, rtol=1e-6)
    return {"c2": float(c2), "c6": float(c6), "ratio_at_8": float(1+c6/(c2*8**4)),
            "source_derivative_c6": source_derivative,
            "terms": dict(zip(('quartic', 'log_pfaffian', 'log_fp', 'cubic_and_tadpoles'),
                              [float(x.real) for x in contractions])),
            "gauge_rank": d, "slice_modes": len(e)}


if __name__ == '__main__':
    from recompute import dump

    wait_for_load()
    result = {n: coefficient(n) for n in (3, 4)}
    dump('two_loop.json', result)
