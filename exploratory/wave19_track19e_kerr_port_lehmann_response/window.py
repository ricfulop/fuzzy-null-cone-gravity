"""Compact triangular broadening of a positive-real paired impedance."""

import numpy as np


def _triangle_hilbert(x, h):
    """PV integral of the normalized triangle against 1/(x-t)."""
    q = np.asarray(x) / h
    result = np.empty_like(q)
    remote = abs(q) >= 128
    inv = 1 / q[remote]
    # Even triangle moments E[t²]=1/6, E[t⁴]=1/15, E[t⁶]=1/28.
    result[remote] = inv*(1 + inv**2*(1/6 + inv**2*(1/15 + inv**2/28))) / h

    def tlog(t):
        return t*np.log(np.where(t != 0, abs(t), 1.0))

    u = q[~remote]
    result[~remote] = (tlog(u+1) - 2*tlog(u) + tlog(u-1)) / h
    return result


def impedance(omega, delta, w, half_width):
    """Return Z/g² for the even measure with weights w/Delta at ±Delta."""
    x = np.atleast_1d(omega)
    output = np.zeros(len(x), dtype=complex)
    weights = w / delta
    h = half_width
    for start in range(0, len(x), 128):
        z = x[start:start+128, None]
        minus, plus = z-delta, z+delta
        real = np.pi/h * (np.maximum(1-abs(minus)/h, 0) + np.maximum(1-abs(plus)/h, 0))
        imag = _triangle_hilbert(minus, h) + _triangle_hilbert(plus, h)
        output[start:start+128] = real @ weights + 1j*(imag @ weights)
    return output


def band_nodes(edge, delta, width, witnesses):
    # Exact maxima of ReZ occur at the piecewise-linear breakpoints or endpoints.
    pole_centers = np.r_[delta, -delta]
    corners = np.unique(np.r_[pole_centers-width, pole_centers, pole_centers+width])
    corners = corners[(corners > -edge) & (corners < 0)]
    return np.unique(np.r_[np.linspace(-edge, 0, 129), corners, witnesses])
