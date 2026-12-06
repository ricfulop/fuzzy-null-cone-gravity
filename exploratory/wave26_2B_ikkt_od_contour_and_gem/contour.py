"""A compact graph deformation of one coordinate with a triangular Jacobian."""
from dataclasses import dataclass

import numpy as np
from scipy.integrate import quad

from reference_model import Model, pf_skew, weyl


def cutoff(s):
    """C2 cutoff: one up to 0.8 and zero from 1 onward."""
    t = np.clip(5 * (s - .8), 0, 1)
    u = 1 - t
    return u**3 * (1 + 3*t + 6*t*t), -150 * (t*u)**2


@dataclass(frozen=True)
class Contour:
    radii: tuple[float, ...]
    split: int
    axis: int
    feature: np.ndarray
    theta: tuple[float, float]

    def map(self, x, *, gradient=False):
        """The derivative row is formed only when requested by the control."""
        x = np.asarray(x)
        a, b = self.theta
        z = x.astype(complex)
        if a == b == 0:
            return z, (np.zeros_like(x) if gradient else 0j)
        norms = [x @ x / self.radii[0]**2]
        if len(self.radii) == 2:
            left, right = x[:self.split], x[self.split:]
            norms = [left @ left / self.radii[0]**2, right @ right / self.radii[1]**2]
        bumps, derivatives = zip(*(cutoff(s) for s in norms))
        envelope = np.prod(bumps)
        feature_value = np.tanh(self.feature @ x)
        shift = a * x[self.axis] + b * feature_value
        z[self.axis] += 1j * envelope * shift
        if gradient:
            envelope_grad = 2 * x * derivatives[0] / self.radii[0]**2
            if len(bumps) == 2:
                envelope_grad[:self.split] *= bumps[1]
                envelope_grad[self.split:] = (
                    2 * x[self.split:] * derivatives[1] * bumps[0] / self.radii[1]**2
                )
            row = shift * envelope_grad + envelope * b * (1 - feature_value**2) * self.feature
            row[self.axis] += envelope * a
            return z, row
        k = int(len(bumps) == 2 and self.axis >= self.split)
        derivative = derivatives[k] / self.radii[k]**2
        if len(bumps) == 2:
            derivative *= bumps[1 - k]
        diagonal = (2 * x[self.axis] * derivative * shift
                    + envelope * (a + b * (1 - feature_value**2) * self.feature[self.axis]))
        return z, np.log1p(1j * diagonal)


class Integrand:
    def __init__(self, n, lorentzian):
        self.model = Model(n)
        self.lorentzian = lorentzian
        self.d = n*n-1
        self.metric = np.array([-1.] + [1.] * 9) if lorentzian else np.ones(10)
        if lorentzian:
            # The pinned temporal-first Weyl ordering uses I for time.
            gamma = np.concatenate((np.eye(16)[None], weyl()[:9].real))
            self.model.cols = np.argmax(abs(gamma), axis=-1)
            self.model.spin = np.take_along_axis(gamma, self.model.cols[..., None], axis=-1)[..., 0]

    def eval(self, x):
        coords = x.reshape(10, self.d)
        adjoint = self.model.adjoint(coords)
        bracket = np.einsum("iab,jb->ija", adjoint, coords)
        action = np.einsum("i,j,ija,ija->", self.metric, self.metric, bracket, bracket) / 4
        phase, logabs = pf_skew(self.model.matrix(adjoint))
        if not self.lorentzian:
            phase /= self.model.phase0
        exponent = (1j if self.lorentzian else -1) * action
        # Holomorphic polynomial insertions, including a nonradial quadrupole.
        gram = coords @ coords.T
        angular = (gram[1, 1] - gram[2, 2])**2 + 4 * gram[1, 2]**2
        obs = np.array([1, 4 * action, angular], complex)
        return logabs + exponent.real, phase * np.exp(1j * exponent.imag), obs


def validations():
    rng = np.random.default_rng(26025)
    jac_err, finite_diff = [], []
    for dim in (1, 8, 80, 150, 240, 500):
        for j in range(8):
            rng_direction = rng.normal(size=dim)
            x = rng_direction / np.linalg.norm(rng_direction) * (1 + .03*j)
            chart = Contour((1.25,), 0, j % dim, rng.normal(size=dim) / dim**.5, (.17, -.28))
            _, row = chart.map(x, gradient=True)
            _, logj = chart.map(x)
            dense = np.eye(dim, dtype=complex)
            dense[chart.axis] += 1j * row
            # Some LAPACK builds leave FP status flags set on a valid factorization.
            with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
                sign, logabs = np.linalg.slogdet(dense)
            if not np.isfinite(sign) or not np.isfinite(logabs) or sign == 0:
                raise FloatingPointError("invalid dense Jacobian determinant")
            jac_err.append(abs(logj - (np.log(sign) + logabs)))
            direction = rng.normal(size=dim) / dim**.5
            h = 1e-6
            plus, _ = chart.map(x + h * direction)
            minus, _ = chart.map(x - h * direction)
            finite_diff.append(abs(((plus - minus)/(2*h)).imag[chart.axis] - row @ direction))
    # Fourier transform of the Gaussian and its second moment, at coupling 2.
    toy_chart = Contour((3.,), 0, 0, np.array([.9]), (.13, .31))
    toy = []
    for degree, exact in [(0, np.sqrt(2*np.pi)*np.exp(-2)),
                          (2, -3*np.sqrt(2*np.pi)*np.exp(-2))]:
        def integrate(chart):
            def value(t):
                if chart:
                    vec, logj = chart.map([t])
                    z = vec[0]
                else:
                    z, logj = t, 0
                return z**degree * np.exp(-z*z/2 + 2j*z + logj)
            cuts = [-np.inf, -3, -3*.8**.5, 0, 3*.8**.5, 3, np.inf]
            return complex(sum(quad(lambda t: value(t).real, lo, hi, epsabs=2e-13)[0]
                               for lo, hi in zip(cuts, cuts[1:])),
                           sum(quad(lambda t: value(t).imag, lo, hi, epsabs=2e-13)[0]
                               for lo, hi in zip(cuts, cuts[1:])))

        real, deformed = integrate(None), integrate(toy_chart)
        toy.append(dict(degree=degree, exact=exact, real_error=abs(real-exact),
                        deformed_error=abs(deformed-exact), paired_error=abs(real-deformed)))
    return dict(max_complex_logdet_error=max(jac_err), jacobian_checks=len(jac_err),
                max_finite_difference_error=max(finite_diff), toy=toy)
