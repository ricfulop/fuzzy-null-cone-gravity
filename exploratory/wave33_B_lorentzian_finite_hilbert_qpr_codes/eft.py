"""A retained-mode cavity and a finite reciprocal Fourier bridge."""
from collections import Counter
from itertools import product
import math

from flint import arb, ctx
import numpy as np
from scipy.linalg import dft, expm, svdvals

from verdict import DESIGN


def cavity(radius):
    # One periodic spatial cell of side 2R, two oscillator polarizations.
    modes = Counter(sum(n*n for n in vector)
                    for vector in product(range(-radius, radius+1), repeat=3)
                    if 0 < sum(n*n for n in vector) <= radius*radius)
    cap = int((arb.pi()*radius**2/arb(3).log()).floor().unique_fmpz())
    allocations = {}
    for order in ("lowest_energy", "preserve_ir_then_highest"):
        shells = sorted(modes)
        if order == "preserve_ir_then_highest":
            shells = shells[:1] + shells[:0:-1]
        used = 0
        kept = {}
        for s in shells:
            if used + 2*modes[s] <= cap:
                kept[s] = 2*modes[s]
                used += kept[s]
        mean = sum((arb(s).sqrt()*m for s, m in kept.items()), arb(0))*arb.pi()/(2*radius)
        allocations[order] = {
            "retained_shell_multiplicities": sorted(kept.items()),
            "oscillators": used,
            "dimension": str(3**used),
            "entropy_nats": str(used*arb(3).log()),
            "area_over_4G": str(arb.pi()*radius**2),
            "area_bound": bool(used*arb(3).log() < arb.pi()*radius**2),
            "vacuum_energy_enclosure": str(mean),
            "vacuum_energy_midpoint": float(mean.mid()),
            "vacuum_density_midpoint": float(mean.mid())/(2*radius)**3,
        }
    full = sum((arb(s).sqrt()*m for s, m in modes.items()), arb(0))*arb.pi()/radius
    return {
        "radius_planck": radius, "mode_cutoff_pR_over_pi": radius, "occupations_per_mode": [0,1,2],
        "undepleted_oscillators": 2*sum(modes.values()), "undepleted_vacuum_energy": str(full),
        "retained_dispersion": "E = |p| on retained modes, p = pi*n/R; extension E(p)=|p| chosen",
        "delta_c_over_c": 0.0,
        "allocations": allocations,
        "same_dimension_vacuum_witness": {
            "dimension": str(3**24),
            "area_bound": bool(24*arb(3).log() < arb.pi()*radius**2),
            "retained_axis_shell_radii": [[1, 2], [1, radius]],
            "energy_difference_enclosure": str(6*arb.pi()*(radius-2)/radius),
        },
    }


def scattering(radius):
    p = np.pi/radius
    # Three opposite-momentum pairs on each of the first axial shells.
    # Rank-one interaction is proportional to the cell integral of four
    # uniform plane waves at zero total momentum in this normalized model.
    free = np.diag(np.repeat([2*p, 4*p], 3))
    v = 0.2/(2*radius)**3
    vertex = np.ones((6,6))*v
    h = free + vertex
    t = 8*radius
    full = expm(-1j*t*h)
    projected = expm(-1j*t*h[:3,:3])
    u = dft(3, scale="sqrtn")
    encoded = expm(-1j*t*(u @ h[:3,:3] @ u.conj().T))
    recovered = u.conj().T @ encoded @ u
    bright = np.diag([2*p, 4*p]) + 3*v*np.ones((2,2))
    full_formula = (expm(-1j*t*bright)[0,0] - np.exp(-2j*p*t))/3
    projected_formula = np.exp(-2j*p*t)*np.expm1(-3j*v*t)/3
    def entry(a):
        return [float(a[1,0].real), float(a[1,0].imag)]
    return {
        "radius_planck": radius, "time_planck": t,
        "pairs": ["x","y","z"], "out_in": ["y","x"],
        "amplitude_full": entry(full), "amplitude_truncated": entry(projected),
        "closed_form_residual": float(max(abs(full[1,0]-full_formula), abs(projected[1,0]-projected_formula))),
        "amplitude_round_trip_error": float(abs(recovered[1,0] - projected[1,0])),
        "amplitude_discarded_shell_error": float(abs(projected[1,0] - full[1,0])),
        "left_retained_shell_probability": float(np.linalg.norm(full[3:,0])**2),
        "positive_gram": True,
    }


def fourier_bridge(size):
    coupling = DESIGN["eft"]["bridge_coupling"]
    # Rank-one coupling pairs |00> with normalized vec(F)/sqrt(n).
    # The matrix below is the evolved bipartite ket at t=1.
    bridge = dft(size, scale="sqrtn")/np.sqrt(size)
    a = np.zeros((size+1,size+1), complex)
    a[0,0] = np.cos(coupling)
    a[1:,1:] = -1j*np.sin(coupling)*bridge
    probs = svdvals(a)**2
    eps = np.sin(coupling)**2
    entropy = float(-probs @ np.log(probs))
    h2 = -(eps*np.log(eps)+(1-eps)*np.log1p(-eps))
    mass = DESIGN["eft"]["fixed_mass_parameter"]
    return {
        "bridge_size": size, "schmidt_tail_weight": float(np.sum(probs[1:])),
        "schmidt_tail_per_mode": probs[1:].tolist(),
        "largest_joint_excited_basis_probability": float(np.max(abs(a[1:,1:])**2)),
        "entropy_nats": entropy, "entropy_per_size_nats": entropy/size,
        "entropy_formula_error": float(abs(entropy-h2-eps*np.log(size))),
        "eq_10_1_ratio_illustration": 2*np.pi*size*mass**2,
    }


def run():
    ctx.prec = 192
    cfg = DESIGN["eft"]
    liv = {}
    for label, energy, linear, quadratic in (
        ("Fermi_LAT_GRB090510", 30, "9.28e19", "1.3e11"),
        ("LHAASO_GRB221009A", 7000, "1.0e20", "6.9e11"),
    ):
        liv[label] = {
            "illustrative_energy_GeV": energy,
            "linear_subluminal_speed_shift_cap_leading_order": energy/float(linear),
            "quadratic_subluminal_speed_shift_cap_leading_order": 1.5*(energy/float(quadratic))**2,
            "linear_scale_GeV": linear, "quadratic_scale_GeV": quadratic,
        }
    return {
        "cavity": [cavity(r) for r in cfg["cavity_radii"]],
        "scattering": [scattering(r) for r in cfg["cavity_radii"]],
        "bridge": [fourier_bridge(n) for n in cfg["bridge_sizes"]],
        "liv_benchmarks": liv,
    }
