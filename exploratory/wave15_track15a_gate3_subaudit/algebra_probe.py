"""Independent operator, finite corner, and cosmology calculations."""
import json
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.linalg import eigh
from scipy.ndimage import gaussian_filter1d
from scipy.special import eval_legendre, expit, roots_legendre
import sympy as sp

HERE = Path(__file__).resolve().parent


def write(name, result):
    with (HERE / name).open("w") as handle:
        json.dump(result, handle, indent=2, allow_nan=False)
        handle.write("\n")


def rigidity():
    r, rstar = sp.symbols("R Rstar", commutative=False)
    ward = sp.expand(r + (1-rstar)*(1-r) - 1)
    assert sp.expand(ward + rstar*(1-r)) == 0
    x, y = sp.symbols("x y", real=True)
    optical = sp.expand(x - x*x)
    assert sp.expand(optical-x*(1-x)) == 0
    # Monochromatic states detect each diagonal eigenvalue.
    assert sp.solve(optical, x) == [0, 1]

    # Complex elastic dynamics from an independently projected screened kernel.
    z, weight = roots_legendre(192)
    spin = np.arange(41)
    legendre = eval_legendre(spin[:, None], z[None, :])
    k = 0.1 * (legendre @ (weight / (1.1**2 - z*z)))
    amplitude = k / (1-0.5j*k)
    impact = 2 * np.sqrt(spin * (spin+1))
    rng = np.random.default_rng(15103)
    random = rng.uniform(0.025, 0.975, size=len(spin))
    sharp = (impact < 18).astype(float)
    filters = {
        "sharp": sharp,
        "smooth_spectral": np.exp(-0.001 * (1 + spin*(spin+1))),
        "impact_sigmoid": expit((18 - impact)/5),
        "gaussian_smeared_sharp": gaussian_filter1d(sharp, 3, mode="nearest", truncate=8.),
        "random_positive_contraction": random,
    }
    rows = {}
    for name, chi in filters.items():
        wave = 16*np.pi * ((2*spin+1) * chi * amplitude) @ legendre
        forward = 16*np.pi * np.dot((2*spin+1)*chi, amplitude.imag)
        quad = np.dot(weight, np.abs(wave)**2)/(64*np.pi)
        expected = 8*np.pi * np.dot((2*spin+1)*chi*(1-chi), np.abs(amplitude)**2)
        rows[name] = {
            "relative_optical_defect": float((forward-quad)/forward),
            "optical_formula_residual": float(forward-quad-expected),
            "operator_defect": float(np.max(chi*(1-chi))),
        }

    # Test the actual Ward split on independent complex vectors, including a
    # nondiagonal positive contraction. Choice u=v=eigenmode isolates the defect.
    basis, _ = np.linalg.qr(rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)))
    weights = rng.uniform(.1, .9, size=8)
    regulator = (basis * weights) @ basis.conj().T
    p = basis[:, 0]
    complement = np.eye(8)-regulator
    measured = np.vdot(p, regulator @ p) + np.vdot(complement @ p, complement @ p) - np.vdot(p, p)
    assert abs(measured + weights[0]*(1-weights[0])) < 1e-14

    positive = sp.diag(1, sp.Rational(1, 2))
    e1 = sp.Matrix([1, 0])
    invisible = positive*(sp.eye(2)-positive)
    assert (e1.T*invisible*e1)[0] == 0 and invisible != sp.zeros(2)
    # A signed diagonal regulator can cancel defects on one optical packet.
    signed = sp.diag(sp.Rational(1, 2), sp.Rational(3, 2))
    packet = sp.Matrix([sp.sqrt(3), 1])
    assert (packet.T*signed*(sp.eye(2)-signed)*packet)[0] == 0
    damped_k = filters["smooth_spectral"] * k
    damped_amp = damped_k / (1 - 0.5j*damped_k)
    nonlinear_defect = np.max(np.abs(damped_amp.imag - abs(damped_amp)**2/2))

    return {"operator_ward_defect_expanded": str(ward), "optical_polynomial": str(optical),
            "spectral_weights_satisfying_polynomial": [0, 1],
            "partial_wave_tests": rows, "nondiagonal_ward_defect": float(measured.real),
            "invisible_mode_exact_defect": str(invisible),
            "signed_single_packet_defect": 0,
            "damped_k_matrix_unitarity_error": float(nonlinear_defect)}


def joint_projection():
    # Exact counterexample to the product prescription. Noncommutation can
    # occur both with a zero intersection and with a nontrivial intersection
    # whose Hamiltonian compression does not preserve the parent Gibbs state.
    first = sp.diag(1, 0)
    second = sp.ones(2)/2
    assert (first*second)**2 != first*second
    assert (2*sp.eye(2)-first-second).nullspace() == []
    h = sp.diag(1, 2, 3, 1)
    p = sp.diag(1, 1, 0, 1)
    b = sp.Matrix([1, 1, 0, 0])
    c = sp.Matrix([1, -1, 1, 0])
    e = sp.Matrix([0, 0, 0, 1])
    q = b*b.T/2 + c*c.T/3 + e*e.T
    meet = b*b.T/2 + e*e.T
    assert q*q == q and p*p == p and meet*meet == meet
    assert len((2*sp.eye(4)-p-q).nullspace()) == 2
    assert p*h == h*p and meet*h != h*meet
    # beta=1, common range basis (b/sqrt(2),e). Restrict the original Gibbs
    # state and compare to Gibbs of the compressed H.
    prob_restricted = (np.exp(-1.)+np.exp(-2.))/2
    prob_compressed = np.exp(-1.5)
    trace_distance = abs(prob_restricted/(prob_restricted+np.exp(-1.))
                         - prob_compressed/(prob_compressed+np.exp(-1.)))

    # Illustrative same-space embedding only: equate fixed-mass spin labels
    # with oscillator number, so the impact cut is occupation indices <40.
    n, keep = 120, 40
    ladder = np.diag(np.sqrt(np.arange(1, n)), 1)
    pos, mom = (ladder+ladder.T)/np.sqrt(2), (ladder-ladder.T)/(1j*np.sqrt(2))
    oscillator = ((mom@mom).real + pos@pos)/2 + .3*(2/35)*np.linalg.matrix_power(pos,3) \
        + .5*(3/35)*np.linalg.matrix_power(pos,4)
    levels, eigenbasis = eigh(oscillator)
    low = eigenbasis[:, :keep]
    occupation = np.diag((np.arange(n)<keep).astype(float))
    window = low @ low.T
    product = window @ occupation
    # Count near-intersections at explicit tolerances, since an SVD with
    # finite precision cannot certify the dimension of the exact meet.
    cosines = np.linalg.svd(low[:keep], compute_uv=False)
    return {
        "exact_zero_intersection": True,
        "exact_zero_intersection_product": str(first*second),
        "exact_nonempty_intersection_dimension": 2,
        "exact_nonempty_meet_h_commutator": str(meet*h-h*meet),
        "meet_gibbs_trace_distance_beta_1": float(trace_distance),
        "illustrative_oscillator_embedding": {
            "ambient_dimension": n, "cutoff_ranks": [keep, keep],
            "relative_impact_h_commutator": float(np.linalg.norm(occupation@oscillator-oscillator@occupation)
                                                  / np.linalg.norm(oscillator)),
            "projector_commutator_operator_norm": float(np.linalg.norm(product-product.T, 2)),
            "product_idempotency_defect_operator_norm": float(np.linalg.norm(product@product-product, 2)),
            "intersection_counts_by_cosine_tolerance": {
                str(tol): int(np.count_nonzero(1-cosines <= tol)) for tol in (1e-6,1e-10,1e-14)
            },
            "principal_angle_cosines": cosines.tolist(),
        },
    }


def handoff():
    mp.mp.dps = 65

    def thermal(nu):
        mean = (nu-1)/2
        log_ratio = mp.log1p(1/mean)
        entropy = mp.log1p(mean) + mean*log_ratio
        capacity = mean*(1+mean)*log_ratio**2
        return mean, entropy, capacity

    nu = 8/(mp.sqrt(6)*mp.pi)
    mean, entropy, capacity = thermal(nu)
    gamma = 4*capacity/entropy
    finite = {}
    for limit in (2, 16, 200, 1000):
        sums = [mp.mpf(0), mp.mpf(0)]
        for ell in range(2, limit+1):
            nu_l = (2*ell-1)*(2*ell+1)*(2*ell+3)/(mp.pi*mp.sqrt(6*(ell-1)*ell**2*(ell+1)**2*(ell+2)))
            _, s, c = thermal(nu_l)
            sums[0] += (2*ell+1)*s
            sums[1] += (2*ell+1)*c
        finite[str(limit)] = float(4*sums[1]/sums[0])

    light = mp.mpf(299792458)
    hbar = mp.mpf("6.62607015e-34")/(2*mp.pi)
    grav = mp.mpf("6.67430e-11")
    mpc = mp.mpf("3.0856775814913673e22")
    planck_length = mp.sqrt(hbar*grav/light**3)
    area_rows = {}
    for h0 in (67, 70, 73):
        hs = h0*1000/mpc
        area_rows[str(h0)] = {
            "H_inverse_s": float(hs),
            "H_over_c_inverse_m": float(hs/light),
            "area_relative_rms": float(mp.sqrt(gamma/(4*mp.pi))*planck_length*hs/light),
        }

    h, g, rho = sp.symbols("H G rho", positive=True)
    w = sp.Symbol("w", real=True)
    transfer = sp.Symbol("Q", real=True)
    derivative = sp.diff(3/(8*g**2*rho), rho) * (-3*h*(1+w)*rho + transfer)
    expected_noninteracting = 9*h*(1+w)/(8*g**2*rho)
    assert sp.simplify(derivative.subs(transfer,0)-expected_noninteracting) == 0
    # A constant random offset to a positive dark density has nonzero RMS
    # but still obeys w=-1 in each realization.
    offset = sp.Symbol("epsilon", real=True)
    a = sp.Symbol("a", positive=True)
    assert sp.diff(sp.log(rho*(1+offset)), a) == 0
    # Interacting counterexample with dust in flat GR: total rho+p >= 0.
    matter, dark, phantom_w = sp.Rational(1, 3), sp.Rational(2, 3), -sp.Rational(5, 4)
    assert matter + (1+phantom_w)*dark == sp.Rational(1, 6)

    return {"nu_limit": float(nu), "mean_occupation_limit": float(mean),
            "entropy_per_mode": float(entropy), "capacity_per_mode": float(capacity),
            "Gamma": mp.nstr(gamma, 48), "Gamma_by_band_limit": finite,
            "planck_length_m": float(planck_length), "horizon_area_rows": area_rows,
            "entropy_rate_no_transfer": str(expected_noninteracting),
            "entropy_rate_with_transfer_into_dark_sector": str(sp.factor(derivative)),
            "w_for_constant_random_density_offset": -1,
            "interacting_example_total_enthalpy": "1/6",
            "interacting_example_dark_w": str(phantom_w)}


if __name__ == "__main__":
    write("algebra_results.json", {"rigidity": rigidity(), "joint_projection": joint_projection(),
                                   "gate6": handoff()})
