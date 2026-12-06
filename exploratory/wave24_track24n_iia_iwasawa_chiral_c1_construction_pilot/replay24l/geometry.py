"""Geometry and KK scale of the CFI section 6.2 vacuum (S3 x S3 cover).

Exact: the so(4) = su(2)+su(2) basis, Milnor scalar curvature (sympy), the
Peter-Weyl Laplacian in each (j1, j2) block, the sigma action and the H = dB statement.
Numerical (mpmath): proportionality V_omega ~ e^{2 phi4} R6 over random moduli and
random Jacobi-satisfying fluxes (the curvature calibration of check G18).
"""
import random
from fractions import Fraction
import common  # noqa: F401
import mpmath as mp
import sympy as sp
import cfi_model as cm

# ----------------------------------------------------------- su(2) + su(2)

def spin_matrices(j2):
    """Spin-j matrices (j = j2/2) as exact sympy matrices J1, J2, J3."""
    j = sp.Rational(j2, 2)
    dim = j2 + 1
    ms = [j - k for k in range(dim)]
    Jp = sp.zeros(dim, dim)
    for k in range(1, dim):
        m = ms[k]
        Jp[k - 1, k] = sp.sqrt(j * (j + 1) - m * (m + 1))
    Jm = Jp.T
    J1 = (Jp + Jm) / 2
    J2 = (Jp - Jm) / (2 * sp.I)
    J3 = sp.diag(*ms)
    return [J1, J2, J3]


def rep_so4(j1x2, j2x2):
    """rho(X_a) = -i J_a (x) 1, rho(Y_a) = 1 (x) -i J_a on V_j1 (x) V_j2."""
    A = spin_matrices(j1x2)
    B = spin_matrices(j2x2)
    I1 = sp.eye(j1x2 + 1)
    I2 = sp.eye(j2x2 + 1)
    X = [sp.kronecker_product(-sp.I * A[k], I2) for k in range(3)]
    Y = [sp.kronecker_product(I1, -sp.I * B[k]) for k in range(3)]
    return X, Y


def z_in_xy(a, b):
    """Z_i = b (X_i + Y_i), Z_(i+3) = sqrt(a b) (X_i - Y_i) for the isotropic Jacobi family."""
    rab = sp.sqrt(sp.Integer(a) * b)
    return [(i, sp.Integer(b), sp.Integer(b)) for i in range(3)] + [(i, rab, -rab) for i in range(3)]


def z_matrices(a, b, j1x2, j2x2):
    X, Y = rep_so4(j1x2, j2x2)
    return [c1 * X[i] + c2 * Y[i] for (i, c1, c2) in z_in_xy(a, b)]


def verify_basis(a, b, w):
    """Count failures of [rho Z_M, rho Z_N] = omega^P_MN rho Z_P in four so(4) irreps (exact)."""
    bad = 0
    for (j1, j2) in ((1, 1), (2, 0), (0, 2), (1, 2)):
        Z = z_matrices(a, b, j1, j2)
        for M in range(6):
            for N in range(6):
                lhs = Z[M] * Z[N] - Z[N] * Z[M]
                rhs = sp.zeros(*lhs.shape)
                for P in range(6):
                    if w[P][M][N]:
                        rhs += w[P][M][N] * Z[P]
                if sp.simplify(lhs - rhs) != sp.zeros(*lhs.shape):
                    bad += 1
    return bad


def milnor_R(w, g):
    """Scalar curvature of the left-invariant metric diag(g) on a unimodular Lie group with
    [Z_M, Z_N] = w^P_MN Z_P:  R = -(1/2) sum_M B(e_M, e_M) - (1/4) sum_{M,N} |[e_M, e_N]|^2."""
    n = len(g)
    killing = 0
    brsq = 0
    for M in range(n):
        for P in range(n):
            for Q in range(n):
                if w[Q][M][P] and w[P][M][Q]:
                    killing += w[Q][M][P] * w[P][M][Q] / g[M]
    for M in range(n):
        for N in range(n):
            for P in range(n):
                if w[P][M][N]:
                    brsq += w[P][M][N] ** 2 * g[P] / (g[M] * g[N])
    return -sp.Rational(1, 2) * killing - sp.Rational(1, 4) * brsq


def laplacian_block(a, b, g, j1x2, j2x2):
    """-Delta on the (j1, j2) Peter-Weyl block for the metric diag(g) in the Z basis (exact)."""
    Z = z_matrices(a, b, j1x2, j2x2)
    L = sp.zeros(*Z[0].shape)
    for M in range(6):
        L -= Z[M] * Z[M] / g[M]
    return sp.simplify(L)


def vacuum_metric(t, tau):
    return [t / tau] * 3 + [t * tau] * 3


def kk_geometry(jmax2=4):
    """Exact geometry of the vacuum metric diag(t/tau, t tau) with tau^2 = u/s = 12, a = 16, b = 4."""
    t = sp.symbols("t", positive=True)
    tau = 2 * sp.sqrt(3)
    a, b = 16, 4
    w = cm.structure_constants([a] * 3, cm.cfi_fluxes(8)["b"])
    g = vacuum_metric(t, tau)
    R6 = sp.simplify(milnor_R(w, g))
    unit = sp.Integer(128) / (t * tau)
    blocks = []
    for j1 in range(0, jmax2 + 1):
        for j2 in range(0, jmax2 + 1):
            if j1 + j2 == 0 or j1 + j2 > jmax2:
                continue
            L = laplacian_block(a, b, g, j1, j2)
            ev = L.eigenvals()
            evs = sorted(((sp.nsimplify(sp.simplify(k / unit)), mult) for k, mult in ev.items()),
                         key=lambda x: float(x[0]))
            # closed form C1 + C2 + J(J+1) over J = |j1-j2| .. j1+j2
            c = lambda k: sp.Rational(k, 2) * (sp.Rational(k, 2) + 1)
            pred = sorted(set(c(j1) + c(j2) + c(J) for J in range(abs(j1 - j2), j1 + j2 + 1, 2)))
            blocks.append({"j1": str(sp.Rational(j1, 2)), "j2": str(sp.Rational(j2, 2)),
                           "eigs_in_units_128_over_t_tau": [[str(e), int(m)] for e, m in evs],
                           "casimir_formula_matches": sorted(e for e, _ in evs) == pred})
    lowest = min(sp.Rational(e[0]) for bl in blocks for e in bl["eigs_in_units_128_over_t_tau"])
    mu1sq = lowest * unit
    ratio = sp.nsimplify(sp.simplify(mu1sq / R6))
    # the J = 0 vector of (1/2, 1/2): eigenvector of the lowest eigenvalue, odd under the factor swap,
    # so f(g1, g2) = <w0, rho(g1) x rho(g2) w0> ~ tr(g1 g2^-1) is sigma-even
    L = laplacian_block(a, b, g, 1, 1)
    w0 = sp.Matrix([0, 1, -1, 0]) / sp.sqrt(2)
    resid = sp.simplify((L * w0 - mu1sq * w0).norm())
    Pswap = sp.Matrix([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]])
    swap_sign = sp.simplify((Pswap * w0).dot(w0))
    # sigma: eta^(i+3) -> -eta^(i+3) maps omega^P_MN -> (-1)^(#indices >= 3) omega^P_MN
    sig_ok = all(w[P][M][N] * (-1) ** ((P >= 3) + (M >= 3) + (N >= 3)) == w[P][M][N]
                 for P in range(6) for M in range(6) for N in range(6))
    # pi rotations in both factors (the Z2 x Z2 automorphisms) fix w0 up to sign
    inv = []
    A = spin_matrices(1)
    for k in range(3):
        U = sp.simplify((-sp.I * sp.pi * A[k]).exp())
        UU = sp.kronecker_product(U, U)
        inv.append(sp.simplify((UU * w0 - w0).norm()) == 0 or sp.simplify((UU * w0 + w0).norm()) == 0)
    return {
        "metric_eta_basis": "l^2 [ (t/tau) sum (eta^i)^2 + t tau sum (eta^(i+3))^2 ], tau^2 = u/s = 12, l = 2 pi sqrt(alpha')",
        "R6_hat": str(R6),
        "R6_hat_times_t_tau": str(sp.simplify(R6 * t * tau)),
        "laplacian_blocks": blocks,
        "lowest_eigenvalue_units_128_over_t_tau": str(lowest),
        "mu1sq_hat_times_t_tau": str(sp.simplify(mu1sq * t * tau)),
        "mu1sq_over_R6": str(ratio),
        "lowest_mode_J0_eigen_residual": str(resid),
        "lowest_mode_swap_eigenvalue": str(swap_sign),
        "sigma_is_automorphism_and_isometry": sig_ok,
        "lowest_mode_invariant_under_Z2xZ2_rotations": all(inv),
        "lowest_mode_function": "f(g1, g2) = tr(g1 g2^-1): invariant under sigma (factor swap), the diagonal centre and conjugation by (gamma, gamma)",
    }


def round_s3_control():
    """P3: round S3 of radius r as SU(2) with |X_a| = r/2: R = 6/r^2, spectrum l(l+2)/r^2; flat T6: R = 0."""
    r = sp.symbols("r", positive=True)
    w = [[[sp.Integer(0)] * 3 for _ in range(3)] for _ in range(3)]
    for (P, M, N) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        w[P][M][N] = 1
        w[P][N][M] = -1
    g = [r ** 2 / 4] * 3
    R = sp.simplify(milnor_R(w, g))
    spec = []
    for l in range(0, 5):
        J = spin_matrices(l)
        L = sp.zeros(l + 1, l + 1)
        for k in range(3):
            L -= (-sp.I * J[k]) * (-sp.I * J[k]) / g[k]
        evs = sorted(set(sp.simplify(e) for e in L.eigenvals()), key=str)
        spec.append({"l": l, "eig": [str(e) for e in evs], "expected": str(sp.Integer(l * (l + 2)) / r ** 2),
                     "ok": len(evs) == 1 and sp.simplify(evs[0] - sp.Integer(l * (l + 2)) / r ** 2) == 0})
    flat = milnor_R([[[0] * 6 for _ in range(6)] for _ in range(6)], [1] * 6)
    return {"R_round_S3": str(R), "R_expected": "6/r**2", "R_ok": sp.simplify(R - 6 / r ** 2) == 0,
            "spectrum": spec, "spectrum_ok": all(s["ok"] for s in spec),
            "R_flat_T6": str(flat), "flat_ok": flat == 0}


# ------------------------------------------------ curvature calibration

def v_omega_real(fl, s, u, t):
    """N=1 potential of W_omega = sum_i (-a_i S - sum_j b_ij U_j) T_i at zero axions (K weights 1)."""
    a, b = fl["a"], fl["b"]
    W = -sum((a[i] * s + sum(b[i][j] * u[j] for j in range(3))) * t[i] for i in range(3))
    FS = 2 * s * (-sum(a[i] * t[i] for i in range(3))) - W
    FU = [2 * u[k] * (-sum(b[i][k] * t[i] for i in range(3))) - W for k in range(3)]
    FT = [2 * t[i] * (-(a[i] * s + sum(b[i][j] * u[j] for j in range(3)))) - W for i in range(3)]
    eK = 1 / (2 * s * 8 * u[0] * u[1] * u[2] * 8 * t[0] * t[1] * t[2])
    return eK * (FS ** 2 + sum(x ** 2 for x in FU) + sum(x ** 2 for x in FT) - 3 * W ** 2)


def calibration_check(n_samples=40, seed=24):
    """V_omega / (e^{2 phi4} R6_hat) over random moduli and random Jacobi-satisfying fluxes."""
    mp.mp.dps = 50
    rng = random.Random(seed)
    ratios = []
    for _ in range(n_samples):
        a = rng.choice([1, 2, 3, 4, 8, 16])
        bs = [rng.choice([-8, -4, -2, -1, 1, 2, 3, 4, 8]) for _ in range(3)]
        b = [[(-bs[j] if i == j else bs[j]) for j in range(3)] for i in range(3)]
        w = cm.structure_constants([a] * 3, b)
        assert cm.jacobi_full(w)[0] == 0
        s = mp.mpf(rng.uniform(0.2, 5))
        u = [mp.mpf(rng.uniform(0.2, 5)) for _ in range(3)]
        t = [mp.mpf(rng.uniform(0.2, 5)) for _ in range(3)]
        tau = [mp.sqrt(u[1] * u[2] / (s * u[0])), mp.sqrt(u[0] * u[2] / (s * u[1])),
               mp.sqrt(u[0] * u[1] / (s * u[2]))]
        g = [t[i] / tau[i] for i in range(3)] + [t[i] * tau[i] for i in range(3)]
        R = milnor_R(w, g)
        if abs(R) < mp.mpf(10) ** -20:
            continue
        e2phi4 = 1 / mp.sqrt(s * u[0] * u[1] * u[2])
        Vw = v_omega_real({"a": [a] * 3, "b": b}, s, u, t)
        ratios.append(Vw / (e2phi4 * R))
    mean = sum(ratios) / len(ratios)
    spread = max(abs(x - mean) for x in ratios)
    return {"n_samples": len(ratios), "ratio_mean": mp.nstr(mean, 30), "ratio_spread": mp.nstr(spread, 5),
            "proportional": bool(spread < mp.mpf(10) ** -40),
            "ratio_rational": str(sp.nsimplify(mp.nstr(mean, 25), rational=True))}


# ------------------------------------------------------- H = dB statement

def h_exactness(h):
    """H = d B with B = -(h/4) sum_i omega_i (left-invariant), so [H] = 0 on the compact cover."""
    fl = cm.cfi_fluxes(h)
    w = cm.structure_constants(fl["a"], fl["b"])
    B = cm.add(*cm.OMEGA2, scale=[Fraction(-h, 4)] * 3)
    diff = cm.add(cm.d(w, B), cm.h_form(fl), scale=[1, -1])
    return {"B": "-(h/4) sum_i omega_i", "dB_minus_H_nonzero_terms": len(diff), "H_exact": len(diff) == 0}


def field_redefinition():
    """T_i -> T_i - i h/4 removes h0 and h_i; returns the shifted flux data (symbolic h)."""
    import vacuum
    h = sp.symbols("h", positive=True)
    fl = cm.cfi_fluxes(h)
    zs = sp.symbols("zS zU1 zU2 zU3 zT1 zT2 zT3")
    W = sp.expand(vacuum.W_cfi(fl)(list(zs)))
    Wn = sp.expand(W.subs({zs[4 + i]: zs[4 + i] - sp.I * h / 4 for i in range(3)}, simultaneous=True))
    poly = sp.Poly(Wn, *zs)
    S, U1, U2, U3, T1, T2, T3 = zs
    co = lambda *m: sp.simplify(poly.coeff_monomial(sp.Mul(*m)))
    return {"shift": "T_i -> T_i - i h/4",
            "h0_new": str(sp.simplify(co(S) / sp.I)),
            "h_new": [str(sp.simplify(-co(u) / sp.I)) for u in (U1, U2, U3)],
            "q_new": [str(sp.simplify(-co(T2, T3))), str(sp.simplify(-co(T1, T3))), str(sp.simplify(-co(T1, T2)))],
            "m_new": str(sp.simplify(co(T1, T2, T3) / sp.I)),
            "e0_new": str(sp.simplify(poly.coeff_monomial(1))),
            "e_new": [str(sp.simplify(co(T) / sp.I)) for T in (T1, T2, T3)],
            "metric_fluxes_unchanged": all(sp.simplify(co(S, T) + 16) == 0 for T in (T1, T2, T3))}


if __name__ == "__main__":
    import json
    print(json.dumps(round_s3_control(), indent=1)[:1200])
    w = cm.structure_constants([16] * 3, cm.cfi_fluxes(8)["b"])
    print("basis failures:", verify_basis(16, 4, w))
    kk = kk_geometry(jmax2=3)
    print(json.dumps({k: v for k, v in kk.items() if k != "laplacian_blocks"}, indent=1))
    for bl in kk["laplacian_blocks"]:
        print(bl)
    print(json.dumps(calibration_check(20), indent=1))
    print(h_exactness(8))
    print(json.dumps(field_redefinition(), indent=1))
