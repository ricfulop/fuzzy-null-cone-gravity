"""SU(2) integral via analytic time-Gaussian moments and spatial Gram quadrature."""

from itertools import product
from math import comb, factorial, prod

import numpy as np
from scipy.special import roots_legendre

from samples import complex_record


def lorentzian_reference(order, top_cut, mass2=1.0, damping=1.0):
    """Eliminate the three temporal color coordinates exactly.

    The remaining integration is over ordered squared singular values of
    the nine spatial rows. The Lorentzian Pfaffian is proportional to the
    fourth power of the signed color Gram determinant.
    """
    nodes, weights = roots_legendre(order)
    unit = (nodes+1)/2
    weights = weights/2
    top, second, third = np.meshgrid(top_cut*unit, unit, unit, indexing="ij")
    values = np.asarray([top, top*second, top*second*third])
    a, b, c = values
    rad_spatial = values.sum(axis=0)
    spatial_quartic = 2*(damping-1j)*(a*b+a*c+b*c)
    temporal_quartic = 2*(damping+1j)*(rad_spatial-values)
    half_variance = 1/(2*(mass2+temporal_quartic))
    gaussian = np.prod(np.sqrt(2*half_variance), axis=0)
    dw = np.einsum("i,j,k->ijk", top_cut*weights, weights, weights) * top**2 * second
    spectral = dw * (a*b*c)**6.5 * (a-b)*(a-c)*(b-c)
    measure = spectral*gaussian*np.exp(-spatial_quartic-mass2*rad_spatial)
    inverse_scale = half_variance/values

    weight = np.zeros(top.shape, complex)
    squared_time = np.zeros_like(weight)
    other_quartic = np.zeros_like(weight)
    for powers in product(range(5), repeat=3):
        k = sum(powers)
        if k > 4:
            continue
        multinomial = (-1)**k*comb(4, k)*factorial(k)/prod(factorial(p) for p in powers)
        coefficients = [
            prod(range(1, 2*p, 2))*inverse_scale[i]**p for i, p in enumerate(powers)
        ]
        term = multinomial*coefficients[0]*coefficients[1]*coefficients[2]
        time_insertion = half_variance * (2*np.asarray(powers)+1)[:, None, None, None]
        weight += term
        squared_time += term*time_insertion.sum(axis=0)
        other_quartic += term*np.sum(temporal_quartic*time_insertion, axis=0)

    den = np.sum(measure*weight)
    return {
        "t2": np.sum(measure*(rad_spatial*weight+squared_time))/(20*den),
        "sym": np.sum(measure*(spatial_quartic*weight+other_quartic))/(4*den),
        "x0sq": np.sum(measure*squared_time)/(2*den),
    }


def refined_lorentzian_reference():
    coarse = lorentzian_reference(order=80, top_cut=18)
    fine = lorentzian_reference(order=104, top_cut=22)
    return {name: complex_record(value, complex(abs(value.real-coarse[name].real),
                                                  abs(value.imag-coarse[name].imag)))
            for name, value in fine.items()}
