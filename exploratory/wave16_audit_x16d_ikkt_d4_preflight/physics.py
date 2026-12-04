"""Independent numerical controls from Martina §6.1 and Komatsu et al. §4.1."""
import itertools
import math
import time
from fractions import Fraction

import numpy as np
from scipy import integrate, optimize, special, stats

PAIRS = np.transpose(list(itertools.combinations(range(4), 2)))


def generators(n):
    """Orthogonal traceless basis, Tr(Ta Tb)=delta_ab (diagonals first)."""
    matrices = []
    for k in range(1, n):
        matrices.append(np.diag([1] * k + [-k] + [0] * (n - k - 1)) / math.sqrt(k * (k + 1)))
    for a, b in itertools.combinations(range(n), 2):
        unit = np.zeros((n, n))
        unit[a, b] = 1
        matrices.extend([(unit + unit.T) / math.sqrt(2), 1j * (unit - unit.T) / math.sqrt(2)])
    return np.array(matrices)


def commutator(a, b):
    return a @ b - b @ a


def adjoints(basis):
    brackets = commutator(basis[:, None], basis[None, :])
    return (brackets.reshape(len(basis)**2, -1) @ basis.reshape(len(basis), -1).conj().T
            ).imag.reshape((len(basis),) * 3)


def majorana(x, omega):
    """Weyl-block representation, Martina (6.6) or (B.5), spin-major ordering."""
    a, b, c, d = x
    mass = (2j * omega) * np.eye(len(a))
    zero = np.zeros_like(mass)
    u, v, w, z = -c-1j*d, -a+1j*b, -a-1j*b, c-1j*d
    return np.block([[zero, mass, u, v], [-mass, zero, w, z],
                     [u, w, zero, -mass], [v, z, mass, zero]])


def pfaffian(matrix):
    """Skew elimination by congruences, with an explicit ordering sign."""
    a = matrix.copy()
    value = 1.0 + 0j
    for i in range(0, len(a) - 1, 2):
        j = i + 1 + np.argmax(np.abs(a[i, i + 1:]))
        if j != i + 1:
            a[[i+1, j], :] = a[[j, i+1], :]
            a[:, [i+1, j]] = a[:, [j, i+1]]
            value = -value
        pivot = a[i, i + 1]
        if pivot == 0:
            return 0j
        value *= pivot
        u, v = a[i:i+2, i+2:]
        a[i+2:, i+2:] += (np.outer(v, u) - np.outer(u, v)) / pivot
    return value


def weyl(x):
    """H in (B.7). The four adjoint matrices are real antisymmetric."""
    a, b, c, d = x
    return np.block([[a-1j*b, -c-1j*d], [-c+1j*d, -a-1j*b]])


def phase_probe():
    rng = np.random.default_rng(165013)
    results = []
    for n in (2, 3, 4):
        f = adjoints(generators(n))
        phases, floors, residuals, negative_control = [], [], [], []
        nonpositive = 0
        for k in range(1200):
            x = rng.normal(size=(4, len(f))) * (0.55 + (k % 17) / 9)
            if k % 6 == 0:
                x[:, n-1:] *= 0.005
            color = np.einsum("ic,abc->iab", x, f)
            p = pfaffian(majorana(color, 1))
            h = weyl(color)
            logdet = 2*np.log(np.linalg.cholesky(h.conj().T @ h + 4*np.eye(len(h))).diagonal().real).sum()
            phases.append(float(np.angle(p)))
            nonpositive += int(p.real <= 0)
            floors.append(math.log(abs(p)) - 2 * len(f) * math.log(2))
            residuals.append(abs(2*math.log(abs(p)) - logdet))
            if k < 100:
                negative_control.append(pfaffian(majorana(color, 1j)).real)
        p0 = pfaffian(majorana(np.zeros((4, len(f), len(f))), 1))
        results.append(dict(n=n, configurations=len(phases), phase_spread=max(phases)-min(phases),
                            minimum_log_floor_ratio=min(floors), maximum_log_det_defect=max(residuals),
                            nonpositive_real_parts=nonpositive,
                            pfaffian_at_origin=p0.real,
                            both_signs_imaginary_mass=bool(min(negative_control)<0<max(negative_control))))
    return results


def diagonal_pf_identity():
    """Exact SU(2) diagonal-SVD Pfaffian, via its Grassmann pairing expansion."""
    from functools import cache
    import sympy as sp
    a, b, c, w = sp.symbols("a b c w")
    I = sp.I
    # Coordinates sqrt(2)*(a,b,c) in the normalized Pauli basis give
    # the real adjoint rotations below, with entries 2a, 2b and 2c.
    x = sp.Matrix([[0, 0, 0], [0, 0, 2*a], [0, -2*a, 0]])
    y = sp.Matrix([[0, 0, -2*b], [0, 0, 0], [2*b, 0, 0]])
    z = sp.Matrix([[0, 2*c, 0], [-2*c, 0, 0], [0, 0, 0]])
    zero = sp.zeros(3)
    mass = 2*I*w*sp.eye(3)
    m = sp.BlockMatrix([[zero, mass, -z, -x+I*y], [-mass, zero, -x-I*y, z],
                        [-z, -x-I*y, zero, -mass], [-x+I*y, z, mass, zero]]).as_explicit()

    @cache
    def pf(indices):
        if not indices:
            return sp.S.One
        i, *rest = indices
        return sum((-1)**k*m[i, j]*pf(tuple(rest[:k]+rest[k+1:]))
                   for k, j in enumerate(rest) if m[i, j] != 0)

    expected = 16*w**2*(2*a*a+2*b*b+2*c*c+2*w*w)**2 + 256*a*a*b*b*c*c
    return bool(sp.expand(pf(tuple(range(12)))-expected) == 0)


def su2_anchor(order, omega2=1.0):
    """Ordered Gram eigenvalues (a,a+b,a+b+c); integrate c analytically."""
    x, weights = special.roots_legendre(order)
    # Map both remaining gaps to [0, infinity) without a hard tail cutoff.
    a = ((1 + x) / (1 - x))[:, None]
    b = a.T
    w = weights * 2 / (1-x)**2
    rate = 2*a + b + omega2
    extent = 3*a + 2*b
    product = a*(a+b)
    # Pf in the chosen Tr(TaTb)=delta basis, expanded in c.
    pf = [16*omega2*(extent+2*omega2)**2 + 32*product*(a+b),
          32*omega2*(extent+2*omega2) + 32*product, 16*omega2]
    prefactor = np.outer(w, w)*b*np.exp(-3*a*a-4*a*b-b*b-omega2*extent)

    def moment(extra):
        return sum(coeff*(b*math.factorial(i+1+extra)/rate**(i+2+extra)
                          + math.factorial(i+2+extra)/rate**(i+3+extra))
                   for i, coeff in enumerate(pf))
    mass = moment(0)
    return float(np.sum(prefactor*(extent*mass+moment(1))) / (8*np.sum(prefactor*mass)))


class Hamiltonian:
    """Color-basis HMC; use (B.10) for the Metropolis potential."""

    def __init__(self, n, omega=1):
        self.t = generators(n)
        self.omega = omega
        self.mass = 4*omega**2 * np.eye(2*len(self.t))
        f = adjoints(self.t)
        inputs = np.eye(4*len(f)).reshape(-1, 4, len(f))
        self.dh = np.stack([weyl(np.einsum("ic,abc->iab", axis, f)) for axis in inputs])
        self.dh_flat = self.dh.reshape(len(self.dh), -1)

    def evaluate(self, x):
        t = self.t
        m = (x @ t.reshape(len(t), -1)).reshape(*x.shape[:-1], *t.shape[1:])
        i, j = PAIRS
        a, b = m[:, i], m[:, j]
        c = commutator(a, b)
        quartic = 0.5*np.sum(abs(c)**2, axis=(1, 2, 3))
        d_a, d_b = commutator(b, c), commutator(c, a)
        force = np.zeros_like(m)
        for p, (left, right) in enumerate(PAIRS.T):
            force[:, left] -= d_a[:, p]
            force[:, right] -= d_b[:, p]
        ds4 = (force.reshape(*x.shape[:-1], -1) @ t.reshape(len(t), -1).conj().T).real
        h = (x.reshape(len(x), -1) @ self.dh_flat).reshape(len(x), *self.mass.shape)
        h_star = h.conj().swapaxes(-1, -2)
        k = h_star @ h + self.mass
        logdet = 2*np.log(np.linalg.cholesky(k).diagonal(axis1=-2, axis2=-1).real).sum(axis=1)
        h_k = np.linalg.solve(k, h_star).conj().swapaxes(-1, -2)
        d_logpf = (h_k.reshape(len(x), -1).conj() @ self.dh_flat.T).real.reshape(x.shape)
        potential = quartic + self.omega**2*np.sum(x*x, axis=(1, 2)) - logdet/2
        return potential, ds4 + 2*self.omega**2*x - d_logpf

    def derivative_check(self, rng):
        x = rng.normal(size=(3, 4, len(self.t)))
        delta = rng.normal(size=x.shape)
        eps = 1e-5
        fd = (self.evaluate(x+eps*delta)[0] - self.evaluate(x-eps*delta)[0]) / (2*eps)
        direct = np.sum(self.evaluate(x)[1]*delta, axis=(1, 2))
        return float(max(abs(fd-direct)))


def chain_stats(samples):
    """Split rank/folded R-hat and Geyer positive monotone-pair ESS."""
    chains, draws = samples.shape
    split = np.concatenate(np.split(samples, 2, axis=1))
    half = draws//2

    def rank_rhat(data):
        rank = special.ndtri((stats.rankdata(data).reshape(data.shape)-0.375)/(data.size+0.25))
        within = np.var(rank, axis=1, ddof=1).mean()
        return float(np.sqrt((half-1)/half + np.var(rank.mean(axis=1), ddof=1)/within))

    centered = split - split.mean(axis=1, keepdims=True)
    power = np.abs(np.fft.rfft(centered, n=2*half, axis=1))**2
    acov = np.fft.irfft(power, axis=1)[:, :half].mean(axis=0)/half
    within = acov[0]*half/(half-1)
    var_plus = (half-1)/half*within + np.var(split.mean(axis=1), ddof=1)
    rho = 1 - (within-acov)/var_plus
    rho[0] = 1
    pair = rho[:2*(half//2)].reshape(-1, 2).sum(axis=1)
    stop = np.flatnonzero(pair <= 0)
    kept = pair[:stop[0]] if len(stop) else pair
    g = max(1.0, float(-1+2*np.minimum.accumulate(kept).sum()))
    ess = chains*draws/g
    return dict(mean=float(samples.mean()), ess=ess, tau_int=g/2, statistical_inefficiency=g,
                rhat=max(rank_rhat(split), rank_rhat(abs(split-np.median(split)))),
                standard_error=float(samples.std(ddof=1)/np.sqrt(ess)),
                batch_standard_error=float(samples.mean(axis=1).std(ddof=1)/np.sqrt(chains)))


def sample(n, *, chains, draws, warmup, seed):
    rng = np.random.default_rng(seed)
    model = Hamiltonian(n)
    defect = model.derivative_check(rng)
    assert defect < 1e-6, defect
    x = rng.normal(size=(chains, 4, len(model.t))) * np.geomspace(0.2, 1.1, chains)[:, None, None]
    energy, force = model.evaluate(x)
    observed = np.empty((2, chains, draws))
    accepted = 0
    start = time.process_time()
    for iteration in range(warmup + draws):
        steps = rng.integers(5, 10)
        step = 0.13
        p = rng.normal(size=x.shape)
        new_x = x.copy()
        new_p = p - step/2 * force
        for k in range(steps):
            new_x += step*new_p
            new_energy, new_force = model.evaluate(new_x)
            new_p -= step*(0.5 if k == steps-1 else 1)*new_force
        delta = new_energy-energy+0.5*np.sum(new_p**2-p**2, axis=(1, 2))
        take = np.log(rng.random(chains)) < -delta
        x[take], energy[take], force[take] = new_x[take], new_energy[take], new_force[take]
        if iteration >= warmup:
            accepted += int(take.sum())
            axis = np.sum(x*x, axis=2)/n
            observed[:, :, iteration-warmup] = (axis[:, 0], axis.mean(axis=1))
    return dict(n=n, chains=chains, draws=draws, warmup=warmup, seed=seed,
                force_derivative_defect=defect, acceptance=accepted/(draws*chains),
                axis=chain_stats(observed[0]), symmetrized=chain_stats(observed[1]),
                cpu_seconds=time.process_time()-start)


def localization():
    """Numerically evaluate (4.2) and (4.5), with a rescaled Gaussian."""
    def z(omega, power=0):
        s = math.sqrt(3)*omega**2/128
        def kernel(t):
            y = (t/s)**2
            return ((y+4)/(y+1))**3 * y/(y+9)*math.exp(-t*t)*y**power
        points = [a*s for a in (1, 3, 12, 48, 192, 768, 3072, 12288) if a*s < 12]
        scaled = 2*integrate.quad(kernel, 0, 12, points=points, epsabs=1e-10, epsrel=2e-12)[0]/s
        trivial = scaled * (2**16*math.pi**14.5/3)
        sphere = 2**8*125*math.pi**15.5*math.exp(27*omega**4/2**14)
        return trivial, sphere

    def closed_partition(om):
        beta = 3*om**4/2**14
        i0 = math.sqrt(math.pi/beta)
        i1 = math.pi*special.erfcx(math.sqrt(beta))
        i2 = ((1-2*beta)*i1+2*beta*i0)/2
        i3 = ((3-2*beta)*i2+2*beta*i1)/4
        i9 = math.pi*special.erfcx(3*math.sqrt(beta))/3
        integral = i0 - 1125/512*i9 + 1125/512*i1 + 27/64*i2 - 27/8*i3
        return (2**16*math.pi**14.5/3)*integral + 2**8*125*math.pi**15.5*math.exp(27*om**4/2**14)

    def logz(om):
        return math.log(sum(z(om)))

    def extent(om):
        return (-2*(om/16)**2*z(om, 1)[0] + 2*(3*om/16)**2*z(om)[1])/sum(z(om))

    # After the printed contour prescription, the finite part of the
    # trivial saddle is a real rational integral. Its partial fractions
    # are 1 - 1125/[512(x²+9)] + 1125/[512(x²+1)]
    # + 27/[64(x²+1)²] - 27/[8(x²+1)³].
    finite_part_over_pi = (-Fraction(1125, 512*3)+Fraction(1125, 512)
                           + Fraction(27, 128)-Fraction(81, 64))
    trivial_residue = 2**16*finite_part_over_pi/3
    min_om = optimize.minimize_scalar(logz, bounds=(3.5, 5), method="bounded",
                                      options={"xatol": 1e-12}).x
    minima_from_correlator = optimize.brentq(extent, 3, 5, xtol=1e-13)
    comparisons = [[om, sum(z(om)), closed_partition(om)] for om in (0.3, 1, 2, 4.2, 8)]
    return dict(omega_minimum=min_om, omega_correlator_zero=minima_from_correlator,
                logz_minimum=logz(min_om), partition_comparisons=comparisons,
                trivial_contour_residue_pi_power=str(trivial_residue),
                total_contour_residue_pi_power=str(trivial_residue+2**8*125),
                extent_small_omega=extent(0.05), extent_large_omega=extent(8.0))
