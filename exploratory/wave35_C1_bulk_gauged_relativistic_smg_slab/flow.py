"""Background-field comparisons. Neither prescription adds a gauge Hilbert space."""

import numpy as np
from scipy.special import iv

from verdict import GATE


def diagnostics():
    slab = []
    for width in GATE["finite_controls"]["widths"]:
        for k in (0.0, 0.5, 1.0, 2.0):
            slab.append({"width": width, "euclidean_k": k, "uniform_slice_amplitudes": [1.0]*width,
                         "gradient_flow_slice_amplitudes": np.exp(-k*k*np.arange(width)).tolist()})
    disk = []
    for k_radius in (0.0, 0.5, 1.0, 2.0):
        r = np.linspace(0.0, 1.0, 9)
        amplitude = r if k_radius == 0.0 else iv(1, k_radius*r)/iv(1, k_radius)
        disk.append({"euclidean_k_times_inner_radius": k_radius, "fractional_radius": r.tolist(),
                     "regular_azimuthal_potential_ratio": amplitude.tolist()})
    return {"slab": slab, "disk_regular_interior": disk,
            "slab_flow_scale": 1.0, "dynamical_flowed_hamiltonian_constructed": False,
            "dynamical_disk_hamiltonian_constructed": False}
