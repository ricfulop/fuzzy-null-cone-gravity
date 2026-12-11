"""Independent constructions from Fock signs, spin ladders and spectral calculus."""
import argparse
from itertools import combinations, product
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.linalg import eigh_tridiagonal, lstsq, svdvals
from scipy.sparse.linalg import LinearOperator, eigsh

CYCLES = [(0, 1, 2), (1, 2, 0), (2, 0, 1)]
EPS = {(i, j): (1, k) for i, j, k in CYCLES}
EPS.update({(j, i): (-1, k) for i, j, k in CYCLES})


def comm(a, b):
    return a @ b - b @ a


def op(a):
    return float(svdvals(a)[0])


def norm(a):
    return float(np.linalg.norm(a))


def cart(plus, minus, z):
    return [(plus + minus) / 2, (plus - minus) / (2j), z]


def angular(states):
    index = {key: n for n, key in enumerate(states)}
    plus = np.zeros((len(states), len(states)), complex)
    for n, (j, m) in enumerate(states):
        if m < j:
            plus[index[j, m + 1], n] = sqrt((j - m) * (j + m + 1))
    return plus, np.diag([m for _, m in states])


def spin(j):
    plus, z = angular([(j, m - j) for m in range(round(2 * j) + 1)])
    return cart(plus, plus.conj().T, z)


def shell(s, depth, area=None):
    """Principal-series radial links, then chiral functional calculus in m blocks."""
    states = [(s + n, m - (s + n)) for n in range(depth)
              for m in range(round(2 * (s + n)) + 1)]
    j, m = np.array(states).T
    index = {key: n for n, key in enumerate(states)}
    plus, z = angular(states)
    kz = np.diag(s * m / (j * (j + 1))).astype(complex)
    for source, (low, magnetic) in enumerate(states):
        high = low + 1
        if (high, magnetic) in index:
            dest = index[high, magnetic]
            radial = (high**2 - s**2) * (high**2 + 1) / (high**2 * (4 * high**2 - 1))
            kz[source, dest] = 1j * sqrt((high**2 - magnetic**2) * radial)
            kz[dest, source] = kz[source, dest].conjugate()
    kp = comm(kz, plus)
    km = kp.conj().T
    L = cart(plus, plus.conj().T, z)
    if area is None:
        return j, m, L, cart(kp, km, kz)

    # Expand the q-number map around the identity to avoid losing its small correction.
    h = pi / (area / 4 + 2)
    corr_plus, corr_minus = np.zeros_like(kp), np.zeros_like(km)
    blocks = {mu: np.flatnonzero(m == mu) for mu in np.unique(m)}
    for sign in (1, -1):
        ell = (s + sign * 1j - 1) / 2
        correction = {}
        for mu, rows in blocks.items():
            eig, u = np.linalg.eigh(kz[np.ix_(rows, rows)])
            z_ch = (mu + sign * 1j * eig) / 2
            def ratio_minus_one(value):
                # The truncation error is O((h*value)^8) in this audit's area range.
                w2 = (h * value)**2
                return (w2 / 6 + w2**2 / 120 + w2**3 / 5040
                        - (np.sinh(h) / h - 1)) / (np.sinh(h) / h)
            da = ratio_minus_one(ell - z_ch)
            db = ratio_minus_one(ell + z_ch + 1)
            delta = da + db + da * db
            correction[mu] = (u * (delta / (np.sqrt(1 + delta) + 1))) @ u.conj().T
        for mu, low in blocks.items():
            if mu + 1 in blocks:
                high = blocks[mu + 1]
                ix = np.ix_(high, low)
                rev = np.ix_(low, high)
                corr_plus[ix] += sign / (2j) * (plus[ix] + sign * 1j * kp[ix]) @ correction[mu]
                corr_minus[rev] += sign / (2j) * correction[mu] @ (plus[ix].T + sign * 1j * km[rev])
    return j, m, L, cart(kp + corr_plus, km + corr_minus, kz)


def fock_action(bits, word):
    sign = 1
    for create, r in reversed(word):
        occupied = bool(bits & (1 << r))
        if occupied == create:
            return None
        sign *= (-1)**((bits & ((1 << r) - 1)).bit_count())
        bits ^= 1 << r
    return bits, sign


def inv1():
    pairs = [2**i + 2**j for i, j in combinations(range(16), 2)]
    index = {bits: n for n, bits in enumerate(pairs)}
    gauges = np.arange(4)
    flux = np.array([((bits & 255).bit_count() + 1) % 2 for bits in pairs])
    flip = [np.eye(4)[:, gauges ^ k] for k in (1, 2, 3)]
    terms = []
    for s, f in product(range(2), range(4)):
        lo, hi = 8 * s + f, 8 * s + f + 4
        terms += [([(True, a), (False, b)], -0.25 * np.eye(4) + flip[s], 0)
                  for a, b in [(lo, hi), (hi, lo)]]
    for f in range(4):
        terms += [([(True, a), (False, b)], np.eye(4), 1)
                  for a, b in [(4 + f, 8 + f), (8 + f, 4 + f)]]
    for dst, src in [((12, 13), (14, 15)), ((14, 15), (12, 13))]:
        terms.append(([(True, dst[0]), (True, dst[1]), (False, src[1]), (False, src[0])],
                      2 * np.eye(4), 0))
    fock = np.zeros((120, 4, 120, 4))
    gauss = 0
    for col, bits in enumerate(pairs):
        fock[col, :, col, :] = -4 * sum(bits & mask == mask for mask in (3 << 12, 3 << 14)) * np.eye(4)
        for word, gauge, delta in terms:
            hit = fock_action(bits, word)
            if hit is not None:
                dest, sign = hit
                row = index[dest]
                fock[row, :, col, :] += sign * gauge
                gauss += int((flux[row] ^ flux[col]) != delta)
    fock = fock.reshape(480, 480)
    electric = np.diag(np.tile([0., 1.4, 1.4, 2.8], 120) + .35 * np.repeat(flux, 4))
    magnetic = -.18 * np.kron(np.eye(120), flip[2])
    energy = np.linalg.eigvalsh(fock + electric + magnetic)
    T = fock + 2 * electric + 3 * magnetic
    sector = np.repeat(flux, 4)
    odd = T * (sector[:, None] != sector)
    eig = np.linalg.eigvalsh(T)
    return dict(dimension=len(T), gauss=gauss, gap=float(energy[1]-energy[0]),
                flux=[int(np.sum(sector == k)) for k in range(2)], vertical=np.bincount(np.tile((gauges & 1) ^ (gauges >> 1), len(pairs))).tolist(),
                stress=float(max(abs(eig))), stress_min=float(eig[0]), stress_max=float(eig[-1]),
                even=[op(T[np.ix_(sector == k, sector == k)]) for k in range(2)], odd=op(odd))


def relations(L, K):
    rot = [comm(L[i], L[j]) - 1j * L[k] for i, j, k in CYCLES]
    mix = [comm(L[i], K[j]) - 1j * EPS[i, j][0] * K[EPS[i, j][1]]
           if i != j else comm(L[i], K[j]) for i, j in product(range(3), repeat=2)]
    return rot + mix + [comm(K[i], K[j]) + 1j * L[k] for i, j, k in CYCLES]


def linearized(L, K, dl, dk):
    zero = np.zeros_like(dl[0])
    rot = [comm(L[i], dl[j]) + comm(dl[i], L[j]) - 1j * dl[k] for i, j, k in CYCLES]
    mix = [comm(L[i], dk[j]) + comm(dl[i], K[j])
           - (1j * EPS[i, j][0] * dk[EPS[i, j][1]] if i != j else zero)
           for i, j in product(range(3), repeat=2)]
    return rot + mix + [comm(K[i], dk[j]) + comm(dk[i], K[j]) + 1j * dl[k] for i, j, k in CYCLES]


def corner():
    W = np.zeros((3, 4, 4), complex)
    L = np.zeros_like(W)
    for i, j in product(range(3), repeat=2):
        if i != j:
            sign, k = EPS[i, j]
            L[i, k + 1, j + 1] = 1j * sign
    for i in range(3):
        W[i, 0, i + 1] = W[i, i + 1, 0] = 1
    return L, W


def floor_check(L, K, rhs):
    """The adjoint normal-equation residual certifies X=Y=0 as a least-squares optimum."""
    return dict(operator=op(rhs), adjoint_residual=max(norm(comm(L, rhs)), norm(comm(K, rhs))))


def e1_controls(slab):
    G, W = corner()
    Z = np.zeros_like(G)
    linear = linearized(G, sqrt(2/3) * W, Z, W)
    _, _, L, K = shell(.5, 2)
    sector_checks = {}
    u1_diagonal = [np.array([[2, 1.5], [1.5, 2]]), np.array([[3, 2], [2, 3]]),
                   np.array([[-1.5, 1], [1, -1.5]])]
    hop_a = np.array([[1.2, -.4], [.3, .9]])
    hop_b = np.array([[.8, .5], [-.2, 1.1]])
    u1_flux = [op(a) for a in u1_diagonal]
    z = np.zeros_like(hop_a)
    u1_odd = op(np.block([[z, hop_a.T, z], [hop_a, z, hop_b.T], [z, hop_b, z]]))
    u1_L, u1_W = np.zeros((3, 7, 7), complex), np.zeros((3, 7, 7), complex)
    for i in range(3):
        u1_L[i, 1:4, 1:4] = G[i, 1:, 1:]
        u1_L[i, 4:, 4:] = G[i, 1:, 1:]
        u1_W[i, 1:4, 0] = op(hop_a) * W[i, 1:, 0]
        u1_W[i, 4:, 0] = op(hop_b) * W[i, 1:, 0]
        u1_W[i, 0, :] = u1_W[i, :, 0].conj()
    zero_u1 = np.zeros_like(u1_L)
    u1_mix = linearized(u1_L, zero_u1, zero_u1, u1_W)[3:12]
    for name, values in [("z2", slab["even"]), ("u1", u1_flux)]:
        identity = np.eye(len(values))
        rhs = np.kron(np.diag(values), np.eye(len(L[0])))
        mixed = floor_check(np.kron(identity, L[0]), np.kron(identity, K[1]), rhs)
        mixed["normalized"] = mixed["operator"] / max(values)
        sector_checks[name] = mixed
    X = np.array([[0, 1], [1, 0]])
    Q = np.diag([1, -1])
    return dict(sectors=sector_checks, u1_odd=u1_odd, u1_block_norms=u1_flux,
                u1_mixed9=[op(a)/max(op(hop_a), op(hop_b)) for a in u1_mix],
                mixed9=[op(x) for x in linear[3:12]],
                boost3=[op(x) for x in linear[12:]], boost_squared_rational=[8, 3],
                broken_corner_gauss=op(.25 * comm(X, Q)), broken_corner_so3=op(.25 * X),
                corner_rotation_charge=max(op(comm(a, np.diag([0, 1, 1, 1]))) for a in G))


def hermitian_basis(n):
    for i in range(n):
        d = np.zeros((n, n), complex)
        d[i, i] = 1
        yield d
        for j in range(i + 1, n):
            for c in (1, 1j):
                d = np.zeros((n, n), complex)
                d[i, j], d[j, i] = c / sqrt(2), c.conjugate() / sqrt(2)
                yield d


def interior_solve(L, K, keep):
    d = len(L[0])
    Z = np.zeros((d, d), complex)
    def pack(matrices):
        complex_entries = np.stack(matrices)[:, keep][:, :, keep].ravel()
        return np.r_[complex_entries.real, complex_entries.imag]
    shift = [Z, Z, np.eye(d)]
    initial = linearized(L, K, [Z]*3, shift)
    basis = list(hermitian_basis(d))
    cols = []
    for r in range(5):
        for B in basis:
            unknowns = [Z]*6
            unknowns[r] = B
            cols.append(pack(linearized(L, K, unknowns[:3], unknowns[3:])))
    weights = lstsq(np.column_stack(cols), -pack(initial), cond=1e-10)[0]
    delta = np.tensordot(weights.reshape(5, -1), basis, axes=1)
    residual = linearized(L, K, delta[:3], [*delta[3:], np.eye(d)])
    return dict(interior=max(op(mat[np.ix_(keep, keep)]) for mat in residual),
                edge=op(residual[4][np.ix_(~keep, ~keep)]), full=op(residual[4]),
                trace_bound=d / int(np.sum(~keep)))


def e2():
    j, _, G, B = shell(.5, 2)
    matter = spin(1.)
    K = [np.kron(a, np.eye(3)) for a in B]
    arbitrary = {}
    for mode in ("inactive", "active"):
        L = [np.kron(a, np.eye(3)) + (np.kron(np.eye(len(j)), b) if mode == "active" else 0)
             for a, b in zip(G, matter)]
        arbitrary[mode] = dict(
            full=floor_check(L[0], K[1], np.eye(len(L[0]))),
            interior_boost_only=floor_check(L[0], np.zeros_like(K[1]),
                                             np.diag(np.repeat(j == .5, 3))),
            **{"interior_all15": interior_solve(L, K, np.repeat(j == .5, 3))})
    scalar_two = np.diag([2., -1., -1.])
    Ltwo = [np.kron(g, np.eye(3)) + np.kron(np.eye(len(j)), sparse.block_diag(
        [np.zeros((1, 1)), a]).toarray()) for g, a in zip(G, spin(.5))]
    scalar_trace = floor_check(Ltwo[0], K[1], np.kron(np.eye(len(j)), scalar_two))
    scalar_trace["normalized"] = scalar_trace["operator"]/op(scalar_two)
    j, _, Lm, Km = shell(.5, 3)
    J2 = np.diag(j * (j + 1))
    A, W = corner()
    N = 1j * W
    P0 = np.diag([1, 0, 0, 0])
    def row(l, k, shift):
        res = linearized(l, k, [np.zeros_like(l[0])]*3, shift)
        scale = max(op(a) for a in shift)
        return dict(rotboost=max(op(a) for a in res[3:12])/scale,
                    boostboost=max(op(a) for a in res[12:])/scale)
    _, _, Lq, Kq = shell(.5, 3, 16384)
    def optimize_rotations(l, k, shift):
        d = len(l[0])
        zero = np.zeros_like(l[0])
        start = np.array(linearized(l, k, [zero]*3, shift))
        basis = np.eye(d*d, dtype=complex).reshape(d*d, d, d)
        vectors = []
        for axis, matrix in product(range(3), basis):
            dl = [zero]*3
            dl[axis] = matrix
            vectors.append(np.asarray(linearized(l, k, dl, [zero]*3)).ravel())
        design = np.column_stack(vectors)
        coeff = lstsq(design, -start.ravel(), cond=1e-10)[0]
        minimum = (start.ravel() + design @ coeff).reshape(15, d, d)
        return max(op(a) for a in minimum)/max(op(a) for a in shift)
    return dict(arbitrary=arbitrary, traceless_scalar=scalar_trace, vector=row(Lm, Km, Lm),
                vector_optimized=optimize_rotations(Lm, Km, Lm),
                dipole=row(Lm, Km, [J2 @ a for a in Lm]),
                coboundary=row(Lm, Km, [1j * comm(J2, a) for a in Km]),
                q_coboundary=row(Lq, Kq, [1j * comm(J2, a) for a in Kq]),
                nonhermitian_undeformed=max(op(a) for a in relations(A, N)),
                nonhermitian_coboundary=row(A, N, [comm(P0, a) for a in N]),
                nonhermitian_vector=row(A, N, A))


def gamma_state(n, shape, beta=1.25):
    q = np.arange(n, dtype=float)
    log = -beta * q / 2
    if shape:
        log[0] = -np.inf
        log[1:] += shape / 2 * np.log(q[1:])
    values = np.exp(log - max(log))
    return values / norm(values)


def e3a(stress):
    points = {}
    for size in (16, 32, 64, 128):
        a = np.diag(np.sqrt(np.arange(1, size)), 1)
        q = (a + a.T) / sqrt(2)
        p = (a.T - a) * (1j / sqrt(2))
        residual = comm(q, p) - 1j * np.eye(size)
        points[str(size)] = dict(interior=op(residual[:-1, :-1]), ceiling=op(residual),
                                 trace=float(abs(np.trace(comm(q, p)))),
                                 state=norm(residual @ gamma_state(size, 28)),
                                 rotation_break=norm(q @ gamma_state(size, 28)))
    lam = 4*pi*stress/2**23
    j, m, L, K = shell(2, 16, 2**23)
    ground = np.eye(len(j))[:, np.flatnonzero((j == 2) & (m == 2))[0]]
    return dict(grids=points, fixed_axis_floor=1.,
                geometry_relative=norm(relations(L, K)[4] @ ground)/lam)


def orbital(n, top, lam):
    """Oscillator raising maps in coupled orbital irreps, followed by block spectral H."""
    blocks = [(l, m) for l in range(top + 1) for m in range(-l, l + 1)]
    idx = {label: i for i, label in enumerate(blocks)}
    dim = n * len(blocks)
    N = np.arange(n)
    spherical = []
    for q in (1, 0, -1):
        rows, cols, vals = [], [], []
        for l, m in blocks:
            new_m = m + q
            for step in (1, -1):
                new_l = l + step
                if (new_l, new_m) not in idx:
                    continue
                # Multiply the angular and oscillator reduced factors before insertion.
                if step == 1:
                    pol = {0: 2*((l+1)**2-m*m), 1: (l+m+1)*(l+m+2),
                           -1: (l-m+1)*(l-m+2)}[q]
                    amp = np.sqrt(pol*(N+l+1.5)/((2*l+1)*(2*l+3)))
                    source, shift = N, 0
                else:
                    pol = {0: 2*(l*l-m*m), 1: (l-m)*(l-m-1),
                           -1: (l+m)*(l+m-1)}[q]
                    amp = (1 if q == 0 else -1)*np.sqrt(pol*(N[1:])/((2*l-1)*(2*l+1)))
                    source, shift = N[:-1], 1
                rows.extend(n*idx[new_l, new_m] + source + shift)
                cols.extend(n*idx[l, m] + source)
                vals.extend(amp)
        spherical.append(sparse.csr_matrix((vals, (rows, cols)), shape=(dim, dim)))
    positive, axial, negative = spherical
    ad = [(negative-positive)/sqrt(2), 1j*(positive+negative)/sqrt(2), axial]
    Q = [(a+a.conj().T)/sqrt(2) for a in ad]
    plus, z = angular(blocks)
    L = [sparse.kron(a, sparse.eye(n), format="csr") for a in cart(plus, plus.conj().T, z)]
    radial = {}
    for l in range(top + 1):
        eigen, U = eigh_tridiagonal(2*N + l + 1.5, -np.sqrt(N[1:] * (N[:-1] + l + 1.5)))
        radicand = eigen + 9 + 6 * lam
        if min(radicand) <= 0:
            raise ValueError("nonpositive mass-shell radicand")
        radial[l] = (U * np.sqrt(radicand)) @ U.T
    H = sparse.block_diag([radial[l] for l, _ in blocks], format="csr")
    def boost(i, v):
        return (Q[i] @ (H @ v) + H @ (Q[i] @ v))/2
    def apply(i, v, kind):
        return L[i] @ v if kind == "L" else boost(i, v)
    def defect(kind, i, j, v):
        ak, bk = ("L", "L") if kind == "LL" else ("K", "K") if kind == "KK" else ("L", "K")
        left = apply(i, apply(j, v, bk), ak) - apply(j, apply(i, v, ak), bk)
        if i == j:
            return left
        sign, k = EPS[i, j]
        target = apply(k, v, "K" if kind == "LK" else "L")
        return left + (-1 if kind == "KK" else 1)*(-1j * sign) * target
    so3 = max(float(sparse.linalg.norm(comm(L[i], L[j])-1j*L[k])) for i, j, k in CYCLES)
    herm = max(float(sparse.linalg.norm(a-a.conj().T)) for a in [*L, *Q, H])
    return idx, L, boost, defect, so3, herm


LABELS = ([("LL", i, j) for i, j, _ in CYCLES]
          + [("LK", i, j) for i, j in product(range(3), repeat=2)]
          + [("KK", i, j) for i, j, _ in CYCLES])


def both_factors(g, o, phi, psi):
    """Apply each total commutator to the true product vector via its two tensor actions."""
    u, v = norm(g), norm(o)
    overlap = float(2 * (np.vdot(g, phi) * np.vdot(psi, o)).real)
    squared = max(0., u*u + v*v + overlap)
    return sqrt(squared), overlap


def geometry_actions(j, L, K, phi, n, omega0, ceiling):
    """Clock-label fibers. Untwist E=omega+q and compress to allowed clock labels."""
    omega = (2*(j-2)).astype(int)
    EL = [np.zeros((n, len(phi)), complex) for _ in LABELS]
    cache = {}
    occupied = np.ones(n, bool)
    for q in range(n):
        E = omega0 + q
        if ceiling and E > n-1:
            occupied[q] = False
            continue
        keep = (omega <= E) & (E-omega < n)
        key = keep.tobytes()
        if key not in cache:
            ids = np.ix_(keep, keep)
            cache[key] = [value @ phi[keep] for value in relations(
                [a[ids] for a in L], [a[ids] for a in K])]
        for k, value in enumerate(cache[key]):
            EL[k][q, keep] = value
    return np.array(EL), occupied


def evaluate_state(orb, n, angular_mix, radial, geometry, phi, scale):
    idx, _, _, defect, _, _ = orb
    psi = np.zeros(n * len(idx), complex)
    for l, m, c in angular_mix:
        psi[n*idx[l, m]:n*(idx[l, m]+1)] = c * radial
    gram = abs(np.vdot(psi, psi) - 1)
    obs, geom, exact, cross, shared = [], [], [], [], []
    for (kind, i, j), gs in zip(LABELS, geometry):
        ov = defect(kind, i, j, psi)
        # Independent dressing-clock register shares the profile, with a separate orbital factor.
        gv = (radial[:, None]*gs).ravel()
        state_g = (radial[:, None]*phi).ravel()
        coupled, overlap = both_factors(gv, ov, state_g, psi)
        obs.append(norm(ov)/scale)
        geom.append(norm(gv)/scale)
        exact.append(coupled/scale)
        cross.append(overlap/scale**2)
        # Identify both radial labels in the residual actions as a diagnostic only.
        # Mixed commutators of shared-radial boosts are evaluated separately.
        direct = ov.reshape(-1, n).T[:, :, None]*phi
        for l, m, c in angular_mix:
            direct[:, idx[l, m], :] += (c*radial)[:, None]*gs
        shared.append(norm(direct)/scale)
    return dict(observer=max(obs), geometry=max(geom), geometry_xy=geom[12],
                quadrature=float(np.hypot(max(obs), geom[12])), joint=max(exact),
                joint_lk=max(exact[3:12]), same_label_sum=max(shared),
                observer_by_relation=obs, geometry_by_relation=geom, joint_by_relation=exact,
                cross_squared_by_relation=cross, normalization_error=float(gram))


def full_spike(orb, n, lam):
    idx, _, _, defect, _, _ = orb
    dim = n*len(idx)
    def action(v):
        return 1j*defect("KK", 0, 1, v)
    rng = np.random.default_rng(56)
    v = rng.standard_normal(dim) + 1j*rng.standard_normal(dim)
    v /= norm(v)
    for _ in range(30):
        w = action(v)
        estimate = norm(w)
        v = action(w/estimate)
        v /= norm(v)
    operator = LinearOperator((dim, dim), matvec=action, dtype=complex)
    eigen, states = eigsh(operator, k=1, which="LM", v0=v, tol=1e-10)
    return dict(power30=estimate/lam, lanczos=float(abs(eigen[0]))/lam,
                eigen_residual=norm(action(states[:, 0])-eigen[0]*states[:, 0])/lam)


def shared_clock(j, L, K, orb, n, phi, radial, angular_mix, lam):
    """Joint generators on G x orbital x a fixed stress eigenspace.

    Embed the geometry boost in the same radial label with E-conserving shifts,
    and project both factors to E <= n-1. Rotations preserve the cap exactly.
    """
    idx, obs_L, obs_K, _, _, _ = orb
    omega = (2*(j-2)).astype(int)
    d = len(j)
    nblocks = len(idx)
    mask = np.tile(np.arange(n)[:, None] + omega <= n-1, (nblocks, 1))
    shifts = omega[:, None] - omega
    Pg = [sparse.csr_matrix(a) for a in L]
    Bg = [{delta: sparse.csr_matrix(a * (shifts == delta)) for delta in (-2, 0, 2)} for a in K]
    wave = np.zeros((n*nblocks, d), complex)
    for l, m, c in angular_mix:
        wave[n*idx[l, m]:n*(idx[l, m]+1)] = c*radial[:, None]*phi
    removed = norm(wave[~mask])**2
    wave *= mask
    if norm(wave) == 0:
        return dict(removed_probability=removed, joint=None)
    wave /= norm(wave)

    def generator(kind, axis, state, sector="both"):
        if kind == "L":
            g = (Pg[axis] @ state.T).T if sector != "obs" else 0
            o = obs_L[axis] @ state if sector != "geo" else 0
        else:
            g = 0
            if sector != "obs":
                g = np.zeros_like(state)
                out = g.reshape(nblocks, n, d)
                for delta, operator in Bg[axis].items():
                    rotated = (operator @ state.T).T.reshape(nblocks, n, d)
                    if delta < 0:
                        out[:, 2:] += rotated[:, :-2]
                    elif delta > 0:
                        out[:, :-2] += rotated[:, 2:]
                    else:
                        out += rotated
            o = obs_K(axis, state) if sector != "geo" else 0
        return (g+o)*mask

    actions = {(kind, i): generator(kind, i, wave) for kind, i in product("LK", range(3))}
    residuals, cross_commutators = [], []
    for kind, i, k in LABELS:
        first, second = kind
        residual = generator(first, i, actions[second, k]) - generator(second, k, actions[first, i])
        if i != k:
            sign, axis = EPS[i, k]
            residual += (1 if kind == "KK" else -1)*1j*sign*actions[second if kind == "LK" else "L", axis]
        residuals.append(norm(residual)/lam)
        if kind == "KK":
            first_geo = generator("K", i, wave, "geo")
            second_geo = generator("K", k, wave, "geo")
            first_obs = actions["K", i] - first_geo
            second_obs = actions["K", k] - second_geo
            cross = (generator("K", i, second_obs, "geo") - generator("K", k, first_geo, "obs")
                     + generator("K", i, second_geo, "obs") - generator("K", k, first_obs, "geo"))
            cross_commutators.append(norm(cross)/lam)
    return dict(removed_probability=removed, joint=max(residuals),
                lk=max(residuals[3:12]), bb_cross=max(cross_commutators), per_relation=residuals)


def e3b(slab):
    stress = slab["stress"]
    lam = 4*pi*stress / 2**23
    j, m, L, K = shell(2, 16, 2**23)
    top = np.eye(len(j))[:, np.flatnonzero((j == 2) & (m == 2))[0]]
    excited = np.eye(len(j))[:, np.flatnonzero((j == 4) & (m == 2))[0]]
    data = {}
    sweeps = {}
    for n, cutoff in [(16, 3), (32, 3), (64, 3), (128, 3), (160, 3), (160, 4)]:
        orb = orbital(n, cutoff, lam)
        geom, _ = geometry_actions(j, L, K, top, n, 0, True)
        psi = gamma_state(n, 28)
        spins = [(1, 1, 1.)]
        baseline = evaluate_state(orb, n, spins, psi, geom, top, lam)
        sweeps[f"{n}/{cutoff}"] = dict(baseline=baseline, so3=orb[4], hermiticity=orb[5],
                                      spike=full_spike(orb, n, lam))
        if n == 160:
            sweeps[f"{n}/{cutoff}"]["wall"] = evaluate_state(
                orb, n, [(cutoff, cutoff, 1.)], psi, geom, top, lam)
        if n != 128:
            continue
        xe, allowed = geometry_actions(j, L, K, excited, n, 4, True)
        xf, _ = geometry_actions(j, L, K, excited, n, 4, False)
        data["l0"] = evaluate_state(orb, n, [(0, 0, 1.)], psi, geom, top, lam)
        data["l2"] = evaluate_state(orb, n, [(2, 2, 1.)], psi, geom, top, lam)
        data["mixed_l1_l2"] = evaluate_state(
            orb, n, [(1, 1, 1/sqrt(2)), (2, 2, 1/sqrt(2))], psi, geom, top, lam)
        data["excited_omega4"] = evaluate_state(orb, n, spins, psi, xe, excited, lam)
        data["angular_wall_l3"] = evaluate_state(orb, n, [(3, 3, 1.)], psi, geom, top, lam)
        clipped = norm(psi[~allowed])**2
        for q in (123, 124, 127):
            at = np.eye(n)[q]
            data[f"ceiling_q{q}"] = dict(
                input_survives=bool(allowed[q]), budget_energy=q+4,
                without_total_cap=evaluate_state(orb, n, spins, at, xf, excited, lam),
                with_total_cap=evaluate_state(orb, n, spins, at, xe, excited, lam) if allowed[q] else None)
        data["ceiling_probability_gamma28"] = clipped
        data["shared_headline"] = shared_clock(j, L, K, orb, n, top, psi, spins, lam)
        data["shared_excited"] = shared_clock(j, L, K, orb, n, excited, psi, spins, lam)
        data["shared_ceiling_q123"] = shared_clock(j, L, K, orb, n, excited, np.eye(n)[123], spins, lam)
        data["shared_ceiling_q124"] = shared_clock(j, L, K, orb, n, excited, np.eye(n)[124], spins, lam)
        unshifted = orbital(n, cutoff, 0.)
        seed = np.zeros(n*len(orb[0]), complex)
        first = n*orb[0][1, 1]
        seed[first:first+n] = psi
        data["mass_shell"] = dict(
            delta_boost_over_lam=[norm(orb[2](axis, seed)-unshifted[2](axis, seed))/lam for axis in range(3)],
            axial_scalar_rxy_floor=1., ground_spin_z=float(np.vdot(seed, orb[1][2] @ seed).real))


        # T is diagonalizable. Orthogonal eigenlabels give squared-norm weighting,
        # including when each label carries a distinct geometry/observer state.
        neg_lam = 4*pi*slab["stress_min"] / 2**23
        neg = orbital(n, cutoff, neg_lam)
        negative_branch = evaluate_state(neg, n, [(2, 2, 1.)], psi, xe, excited, lam)
        positive_branch = evaluate_state(orb, n, spins, psi, geom, top, lam)
        by_relation = np.sqrt((np.square(negative_branch["joint_by_relation"])
                               + np.square(positive_branch["joint_by_relation"]))/2)
        data["entangled_matter"] = dict(eigenvalues=[slab["stress_min"], slab["stress_max"]],
                                       negative_branch=negative_branch, positive_branch=positive_branch,
                                       per_relation=by_relation.tolist(), joint=float(max(by_relation)))
    peak = sweeps["128/3"]["baseline"]["quadrature"]
    return dict(sweeps=sweeps, stress=data, decay=peak/sweeps["16/3"]["baseline"]["quadrature"],
                fixed_axis_floor=1.0, lam=lam)


def tensor_witness():
    G = np.array([[0, 1j], [1j, 0]])
    O = np.diag([2j, -1j, 0])
    p = np.array([1, 1])/sqrt(2)
    q = np.array([1, 0, 0])
    exact = norm((np.kron(G, np.eye(3))+np.kron(np.eye(2), O)) @ np.kron(p, q))
    gram, cross = both_factors(G @ p, O @ q, p, q)
    return dict(explicit=exact, gram=gram, cross=cross,
                discrepancy=abs(exact-gram), quadrature=float(np.hypot(norm(G @ p),norm(O @ q))))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path(__file__).parent / "results/physics.json")
    out = parser.parse_args().output
    slab = inv1()
    result = dict(slab=slab, e1=e1_controls(slab), e2=e2(), e3a=e3a(slab["stress"]), e3b=e3b(slab))
    result["tensor_witness"] = tensor_witness()
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
