"""Single-flavour, Phi1-decay Dirac leptogenesis in abundance variables Y=n/s."""
from functools import lru_cache
import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import kn as _bessel_kn, kve as _bessel_kve

PI = math.pi
MP_RED = 2.43536e18
YIELD_TO_ETA = (28 / 79) * PI ** 4 * 3.9091 / (45 * 1.2020569031595942)

def _k1_over_k2(z: float) -> float:
    return float(_bessel_kve(1, z) / _bessel_kve(2, z))


def _y_eq_shape(z: float) -> float:
    """(1/2) z^2 K_2(z): equals 1 at z -> 0, so Y_eq(z) = Y_eq(0) * shape(z)."""
    return 0.5 * z * z * float(_bessel_kn(2, z))


def _hubble_M1(M1: float, gstar: float) -> float:
    """H(T = M1) = sqrt(pi^2 g_* / 90) M1^2 / M_P(reduced)  (BDP Eq. 3 in reduced-Planck form)."""
    return math.sqrt(PI * PI * gstar / 90.0) * M1 * M1 / MP_RED


def _entropy_M1(M1: float, gstar: float) -> float:
    return (2.0 * PI * PI / 45.0) * gstar * M1 ** 3


# =============================================================================================
# Gauge annihilation Phi Phi-bar -> SM for an SU(2) doublet with Y = 1/2
# =============================================================================================
# Reaction density (Luty; Giudice et al.; BDP App. B conventions):
#   gamma_A(z) / M^4 = (1 / (64 pi^4 z)) Int_4^inf dx sigma_hat(x) sqrt(x) K_1(z sqrt(x)),
#   sigma_hat(s) = (1 / (8 pi s)) Int dt Sum|M|^2 (all initial and final internal d.o.f.),
# entering dY_Sigma/dz = -(2 gamma_A / (s H z)) [ (Y_Sigma / Y_Sigma^eq)^2 - 1 ].

# Standard field content of the W47 bath below M_Phi1 (pillar_c2.py:37): SM + S + a + 2Q + 2D.
# Weyl-doublet count N_D (complex scalar weighted 1/2) and Sum_f Y_f^2 (Weyl, colour-multiplied,
# complex scalar weighted 1/2): SM 3 generations (12; 10), Higgs (0.5; 0.25),
# vector-like 2Q (12; 2/3), 2D (0; 4/3).
_N_DOUBLET = 12.0 + 0.5 + 12.0
_SUM_Y2 = 10.0 + 0.25 + 2.0 / 3.0 + 4.0 / 3.0


def _sigma_hat_standard(x: np.ndarray, g2: float, gY: float) -> np.ndarray:
    """Reduced cross section for Phi Phi-bar -> VV, f f-bar, H H-bar (massless final states).

    Gauge-boson pairs: Sum|M|^2 = [S_sym + S_anti (t - u)^2 / s^2] * F_sQED(t, u), the colour
    factorisation that reproduces the squark result (7/48 + 3 (u-t)^2 / (16 s^2)) for SU(3)
    triplets. For the doublet: S_sym(WW) = 3/8 g2^4, S_anti(WW) = 3/4 g2^4, BB = 1/8 gY^4,
    WB = 3/8 g2^2 gY^2; F_sQED = 8 B(t, u) is the scalar-QED |M|^2 / e^4.
    Fermion and Higgs pairs via s-channel W/B: beta^3 [g2^4 (3/4) N_D + gY^4 (1/2) Sum Y^2] / (12 pi).
    Threshold check: sigma_hat -> beta (3 g2^4 + 6 g2^2 gY^2 + gY^4) / (16 pi), i.e.
    Sum_init sigma v = (3 g2^4 + 6 g2^2 gY^2 + gY^4) / (64 pi M^2), the scalar-doublet s-wave of
    Cirelli-Fornengo-Strumia hep-ph/0512090 (n = 2, Y = 1/2).
    """
    x = np.asarray(x, dtype=float)
    beta = np.sqrt(np.clip(1.0 - 4.0 / x, 0.0, 1.0))
    ib0, ib2 = _b_integrals(beta)
    g24, gY4, g2gY = g2 ** 4, gY ** 4, g2 * g2 * gY * gY
    bracket = (0.5 * g24) * (0.375 * ib0 + 0.75 * beta * beta * ib2) + (gY4 / 16.0) * ib0 + 0.375 * g2gY * ib0
    s_vv = (beta / (16.0 * PI)) * 8.0 * bracket
    s_ff = beta ** 3 * (g24 * 0.75 * _N_DOUBLET + gY4 * 0.5 * _SUM_Y2) / (12.0 * PI)
    return s_vv + s_ff


_GL_C_NODES, _GL_C_WEIGHTS = np.polynomial.legendre.leggauss(24)


def _b_integrals(beta: np.ndarray):
    """I0 = Int_{-1}^{1} dc B(c), I2 = Int dc c^2 B(c), with
    B = 1 - (1-b^2)[1/(1-bc) + 1/(1+bc)] + ((1-b^2)^2/2)[1/(1-bc)^2 + 1/(1+bc)^2] + (1-b^2)^2/(1-b^2c^2)."""
    beta = np.asarray(beta, dtype=float)
    i0 = np.empty_like(beta)
    i2 = np.empty_like(beta)
    small = beta < 0.05
    big = ~small
    if np.any(big):
        b = beta[big]
        om = 1.0 - b * b
        L = np.log((1.0 + b) / (1.0 - b)) if np.all(b < 1.0) else np.log((1.0 + b) / np.maximum(1.0 - b, 1e-300))
        i0[big] = 2.0 * (2.0 - b * b) - om * (1.0 + b * b) * L / b
        a1 = (L / b - 2.0) / (b * b)                                   # Int c^2/(1-b^2c^2)
        a2 = (2.0 * b / om - 2.0 * L + 2.0 * b) / (b ** 3)             # Int c^2/(1-bc)^2 (each)
        i2[big] = 2.0 / 3.0 - om * 2.0 * a1 + 0.5 * om * om * 2.0 * a2 + om * om * a1
    if np.any(small):
        b = beta[small][:, None]
        c = _GL_C_NODES[None, :]
        om = 1.0 - b * b
        B = (1.0 - om * (1.0 / (1.0 - b * c) + 1.0 / (1.0 + b * c))
             + 0.5 * om * om * (1.0 / (1.0 - b * c) ** 2 + 1.0 / (1.0 + b * c) ** 2)
             + om * om / (1.0 - b * b * c * c))
        i0[small] = B @ _GL_C_WEIGHTS
        i2[small] = (B * c * c) @ _GL_C_WEIGHTS
    return i0, i2


_GL_W_NODES, _GL_W_WEIGHTS = np.polynomial.legendre.leggauss(64)


def _gamma_a_table(zs: np.ndarray, g2: float, gY: float) -> np.ndarray:
    """Gauss-Legendre evaluation after sqrt(x) = 2 + w^2/z."""
    zs = np.asarray(zs, dtype=float)[:, None]
    w = 3.5 * (_GL_W_NODES + 1.0)[None, :]
    wt = 3.5 * _GL_W_WEIGHTS[None, :]
    sx = 2.0 + w * w / zs
    x = sx * sx
    sig = _sigma_hat_standard(x.ravel(), g2, gY).reshape(x.shape)
    arg = zs * sx
    integrand = (4.0 * w / zs) * x * _bessel_kve(1, arg) * np.exp(-arg) * sig
    return (integrand * wt).sum(axis=1) / (64.0 * PI ** 4 * zs[:, 0])


@lru_cache(maxsize=16)
def annihilation_table(g2, g_y):
    z = np.geomspace(0.005, 60.0, 500)
    return np.log(z), np.log(_gamma_a_table(z, g2, g_y))


def gauge_thermalization_rates(z: float, m1: float, g2: float, g_y: float, gstar: float) -> dict:
    """Return exact Gamma_gauge / H per equilibrium Phi_1 particle and linearized pair relaxation rate."""
    hubble = _hubble_M1(m1, gstar)
    entropy = _entropy_M1(m1, gstar)
    y_weyl = 45.0 / (2.0 * PI ** 4 * gstar)
    lz, lgamma = annihilation_table(g2, g_y)
    gamma_a = math.exp(float(np.interp(math.log(z), lz, lgamma))) * (m1 ** 4)
    neq_n = 4.0 * _y_eq_shape(z) * y_weyl * (entropy / z ** 3)
    h_z = hubble / (z * z)
    gamma_per_particle_over_h = gamma_a / (neq_n * h_z)
    return {
        "z": float(z),
        "Gamma_gauge_per_eq_particle_over_H": float(gamma_per_particle_over_h),
        "linearized_pair_relaxation_over_H": float(4.0 * gamma_per_particle_over_h),
    }


def solve(y_nu1=0.005, y_u1=0.040, sin_delta=1.0, g2=0.5808, g_y=0.4186,
          method="LSODA", rtol=1e-8, initial_nu_fraction=0.0, scattering=True,
          *, m1=1e12, m2=3e12, y_nu2=0.080, y_u2=0.080, gstar=171.75,
          z_initial=0.1, initial_doublet_fraction=1.0, n_gen_nu: int = 1):
    hubble = _hubble_M1(m1, gstar)
    entropy = _entropy_M1(m1, gstar)
    weight = y_nu1 ** 2 + 3 * y_u1 ** 2
    width = m1 * weight / (16 * PI)
    branch = y_nu1 ** 2 / weight
    # Optical theorem gives Im Pi_11 = M_1 Gamma_1. Normalize the CP
    # difference to the total width of Phi1 plus its antiparticle.
    epsilon = (3 / (8 * PI)) * y_nu1 * y_nu2 * y_u1 * y_u2 * sin_delta / weight
    epsilon *= m1 ** 2 / (m2 ** 2 - m1 ** 2)
    y_weyl = 45 / (2 * PI ** 4 * gstar)
    eps_scale = 1e-6
    lz, lgamma = annihilation_table(g2, g_y)

    def rates(z):
        neq = 4 * _y_eq_shape(z)
        d = width / hubble * z * _k1_over_k2(z)
        denominator = hubble * entropy / m1 ** 4 / z ** 4 * y_weyl
        a = math.exp(float(np.interp(math.log(z), lz, lgamma))) / denominator
        scatter = 0.0
        if scattering:
            contact = 15 * (y_nu1 * y_u1) ** 2 * z ** -8 / PI ** 5
            scatter = contact / (1 + (15 * 64 / 9) * z ** -4) / denominator
        washout = 1.5 * (0.5 * branch * d * neq + scatter)
        return neq, d, a, scatter, washout

    def rhs(z, state):
        n, asym, nu = state
        neq, d, a, scatter, washout = rates(z)
        return [
            -d * (n - neq) - 2 * a * ((n / neq) ** 2 - 1),
            epsilon / eps_scale * d * (n - neq) - washout * asym,
            branch * d * (n - neq * nu / (2 * n_gen_nu)) + 2 * scatter * (1 - nu / (2 * n_gen_nu)),
        ]

    def jacobian(z, state):
        neq, d, a, scatter, washout = rates(z)
        return [
            [-d - 4 * a * state[0] / neq ** 2, 0, 0],
            [epsilon / eps_scale * d, -washout, 0],
            [branch * d, 0, (-branch * d * neq / 2 - scatter) / n_gen_nu],
        ]

    initial_doublet = initial_doublet_fraction * 4 * _y_eq_shape(z_initial)
    result = solve_ivp(rhs, (z_initial, 35), [initial_doublet, 0, 2 * n_gen_nu * initial_nu_fraction],
                       method=method, jac=jacobian, rtol=rtol, atol=rtol * 1e-4)
    if not result.success:
        raise RuntimeError(result.message)
    _, asym, nu = result.y[:, -1]
    return {"solver": method, "g2": g2, "gY": g_y, "sin_delta": sin_delta,
            "eta_B": float(YIELD_TO_ETA * y_weyl * eps_scale * asym),
            "delta_neff": float(nu / 2 * (10.75 / gstar) ** (4 / 3)),
            "k_decay": width / hubble, "b_nu": branch, "epsilon": epsilon,
            "initial_nu_fraction": initial_nu_fraction, "n_gen_nu": n_gen_nu,
            "rhs_calls": result.nfev}
