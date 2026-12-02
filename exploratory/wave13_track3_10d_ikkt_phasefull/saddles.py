"""Parity controls, exact local Pfaffian derivatives, and saddle tests."""

from __future__ import annotations

from pathlib import Path
import json

import numpy as np
from scipy.optimize import root

from ikkt import EXPLORATORY, Model, comm, determinant_phase_log, su_n_basis
from critical_ikkt_susy_branes import su2_spin_rep
from samples import complex_record

WAVE11 = EXPLORATORY / "wave11_pillar2_lorentzian_ikkt_emergent_corner"


def random_background(model, seed):
    return np.random.default_rng(seed).normal(scale=0.5, size=(10, model.rank))


def wave11_backgrounds():
    d4 = Model(4)
    internal3 = su_n_basis(3)
    j2, j4 = [su2_spin_rep(n) for n in (2, 4)]
    d6 = Model(6)
    external = [np.kron(v, np.eye(3)) for v in j2]
    mixes = (
        internal3[0], internal3[1], internal3[2], internal3[3],
        internal3[4]+0.7*internal3[7], internal3[5]+0.8*internal3[6],
    )
    internal = [np.kron(np.eye(2), v) for v in mixes]
    coupled = sum(np.kron(a, internal3[i]) for a, i in zip(j2, (0, 3, 5)))
    rng4 = np.random.default_rng(99)
    time4 = rng4.normal(scale=0.4, size=d4.rank) @ d4.flat_basis
    int4 = (rng4.normal(scale=0.4, size=(6, d4.rank)) @ d4.flat_basis).reshape(6, 4, 4)
    by_name = {
        "N4_S2_4_X0_nonzero_6D_flux": d4.coordinates(
            np.asarray([time4.reshape(4, 4), *j4, *int4])
        ).real,
        "N6_X0_coupled_H_chiral_6D": d6.coordinates(np.asarray([coupled, *external, *internal])).real,
        "N6_X0_internal_VEV_chiral_6D": d6.coordinates(
            np.asarray([np.kron(np.eye(2), internal3[6]), *external, *internal])
        ).real,
        "N6_factorized_X0_ext_only": d6.coordinates(
            np.asarray([external[2], *external, *internal])
        ).real,
    }
    return by_name


def scaled_exterior(x, lam):
    candidate = x.copy()
    candidate[1:4] *= lam
    return candidate


def phase_grid(model, x, grid):
    base = model.fermion(scaled_exterior(x, 0.0))
    sv = np.linalg.svd(base, compute_uv=False)
    relative_sigma_min = float(sv[-1] / sv[0])
    base_phase, _ = model.weight(base)
    coefficients = None
    if relative_sigma_min > 1e-12:
        derivative = np.zeros_like(x)
        derivative[1:4] = x[1:4]
        inv, _ = model.inverse(base)
        increment = model.fermion(derivative)
        if model.fermion_mass is not None:
            increment -= model.fermion_mass
        shift = inv @ increment
        cube = shift @ shift @ shift
        coefficients = {
            "linear": complex_record(np.trace(shift) / 2),
            "quadratic": complex_record(-np.trace(shift @ shift) / 4),
            "cubic": complex_record(np.trace(cube) / 6),
        }
    rows = []
    for lam in grid:
        fermion = model.fermion(scaled_exterior(x, lam))
        phase, logabs = model.weight(fermion)
        # Only the nonsingular branch at the expansion point defines a local log.
        relative = phase * base_phase.conjugate() if coefficients is not None else None
        rows.append({
            "lambda": lam, "phase_absolute": complex_record(phase),
            "phase_relative_to_lambda_zero": float(np.angle(relative)) if relative is not None else None,
            "log_abs_pf": logabs if np.isfinite(logabs) and (coefficients is not None or lam != 0) else None,
        })
    return {"sigma_min_over_max_at_zero": relative_sigma_min, "log_coefficients": coefficients,
            "scan": rows}


def configuration_checks():
    results = []
    for n in (2, 3, 4, 6):
        model = Model(n)
        x = random_background(model, 700+n)
        phase, logabs = model.weight(model.fermion(x))
        lorentzian = Model(n, signature="L")
        phase_l, _ = lorentzian.weight(lorentzian.fermion(x))
        phase_det, log_det = determinant_phase_log(model.fermion(x))
        spatial = x.copy()
        spatial[1:4] *= -1
        w3, l3 = model.weight(model.fermion(spatial))
        static = x.copy()
        static[0] = 0
        missing = x.copy()
        missing[9] = 0
        commute = x.copy()
        commute[4:, :n*(n-1)] = 0
        controls = {}
        for name, point in (("static", static), ("missing_x9", missing), ("commuting_internal", commute)):
            fermion = model.fermion(point)
            sv = np.linalg.svd(fermion, compute_uv=False)
            control_phase, _ = model.weight(fermion)
            resolved = sv[-1] > sv[0] * 1e-12
            controls[name] = {
                "abs_sin_phase": float(abs(control_phase.imag)) if resolved else None,
                "sign": int(np.sign(control_phase.real)) if resolved else None,
                "sigma_min_over_max": float(sv[-1] / sv[0]),
            }
        rotation = np.random.default_rng(810+n).normal(size=x.shape)
        xc = x + 0.13j * rotation
        y = rotation / np.linalg.norm(rotation)
        direction = np.sum(model.score(xc) * y)
        dt = 2e-5
        bp, bm = [sum(model.boson(xc + sign*dt*y)[:3]) for sign in (1, -1)]
        (wp, lp), (wm, lm) = [
            model.weight(model.fermion(xc + sign*dt*y)) for sign in (1, -1)
        ]
        fd = (bp-bm - (lp-lm) - 1j*np.angle(wp/wm))/(2*dt)
        results.append({
            "n": n, "coordinate_rank": int(np.linalg.matrix_rank(x)),
            "phase_e": complex_record(phase), "phase_l": complex_record(phase_l),
            "pf_det_log_error": abs(2*logabs - log_det),
            "pf_det_phase_error": abs(phase**2 - phase_det),
            "space_parity_abs_log_error": abs(l3-logabs),
            "space_parity_phase_error": abs(w3-phase.conjugate()),
            "single_axis_conjugation_max_error": max(
                abs(model.weight(model.fermion(x*np.where(np.arange(10) == i, -1, 1)[:, None]))[0]
                    - phase.conjugate()) for i in range(10)
            ),
            "holomorphic_score_relative_error": float(abs(fd-direction)/max(1, abs(direction))),
            "controls": controls,
        })
    model = Model(4)
    x = random_background(model, 1541)
    mat = model.fields(x)
    mat[9] = mat[0] @ mat[0]
    mat[9] -= np.trace(mat[9]) / 4 * np.eye(4)
    x = model.coordinates(mat).real
    phase, _ = model.weight(model.fermion(x))
    witness = {
        "seed": 1541, "span_rank": int(np.linalg.matrix_rank(x)),
        "norm_time_commutator_x9": float(np.linalg.norm(comm(mat[0], mat[9]))),
        "min_other_time_internal_commutator": float(np.min(np.linalg.norm(
            comm(mat[0], mat[4:9]), axis=(1, 2)
        ))),
        "phase_e": complex_record(phase),
    }
    return {"points": results, "one_commuting_time_pair_witness": witness}


def slice_stationary(model, x):
    """Find a projected complex critical point and evaluate the discarded force."""
    directions = np.zeros((2, *x.shape))
    directions[0, 0] = x[0]
    directions[1, 1:4] = x[1:4]
    rest = x.copy()
    rest[:4] = 0

    def field(z):
        return rest + np.einsum("a,amc->mc", z, directions)

    def residual(z):
        v = model.score(field(z[:2] + 1j*z[2:]))
        projected = np.einsum("amc,mc->a", directions, v)
        return np.r_[projected.real, projected.imag]

    candidates = [
        root(residual, np.array(start), tol=1e-10)
        for start in ((0.45, 0.45, 0.0, 0.0), (0.45, 0.45, 0.25, -0.25))
    ]
    best = min(candidates, key=lambda candidate: float(np.linalg.norm(candidate.fun)))
    z = best.x[:2] + 1j*best.x[2:]
    score = model.score(field(z))
    real_score = model.score(field(np.array([0.45, 0.45])))
    return {
        "scales": [complex_record(item) for item in z],
        "projected_residual": float(np.linalg.norm(best.fun)),
        "full_residual_per_coordinate": float(np.linalg.norm(score)/np.sqrt(score.size)),
        "real_seed_imag_score_per_coordinate": float(np.linalg.norm(real_score.imag)/np.sqrt(score.size)),
        "real_seed_real_score_per_coordinate": float(np.linalg.norm(real_score.real)/np.sqrt(score.size)),
        "slice_stationary": bool(np.linalg.norm(best.fun) < 1e-8),
        "full_stationary": bool(np.linalg.norm(score) < 1e-8),
    }


def bosonic_spheres(omega):
    n = 4
    rows = []
    for axes in ((1, 2, 3), (0, 4, 5)):
        model = Model(n, omega=omega, flux_axes=axes, mass2=0)
        for radius in (omega/8, 3*omega/8):
            matrices = np.zeros((10, n, n), complex)
            matrices[list(axes)] = radius * np.asarray(su2_spin_rep(n))
            x = model.coordinates(matrices).real.copy()
            _, grad = model.boson(x, True)
            dt = 2e-6
            hessian = np.empty((x.size, x.size))
            for column, e in enumerate(np.eye(x.size).reshape(x.size, *x.shape)):
                gp, gm = [model.boson(x + sign*dt*e, True)[1] for sign in (1, -1)]
                hessian[:, column] = ((gp-gm)/(2*dt)).real.ravel()
            eig = np.linalg.eigvalsh((hessian+hessian.T)/2)
            stats = model.observables(x)
            rows.append({
                "axes": list(axes), "radius": radius, "grad_norm": float(np.linalg.norm(grad)),
                "hessian_min": float(eig[0]), "hessian_negative": int(np.sum(eig < -1e-8)),
                "hessian_zero": int(np.sum(abs(eig) < 1e-8)),
                "hessian_positive": int(np.sum(eig > 1e-8)),
                "cs045": float(stats["cs045"].real), "i3": float(stats["i3"].real),
                "coordinate_rank": int(np.linalg.matrix_rank(x)),
            })
    return rows


def run_saddles():
    backgrounds = wave11_backgrounds()
    grid = [-0.15, -0.10, -0.05, -0.02, -0.005, -0.002, 0.0,
            0.002, 0.005, 0.02, 0.05, 0.10, 0.15]
    controls = configuration_checks()
    old_path = WAVE11 / "module2b_results.json"
    archived = json.loads(old_path.read_text())["test1_chiral_6d_cs_induction_audit"]
    scans = {}
    for name, x in backgrounds.items():
        n = int(name[1])
        models = {sig: Model(n=n, signature=sig) for sig in ("E", "L")}
        phase_curves = {sig: phase_grid(model, x, grid) for sig, model in models.items()}
        matrices = models["E"].fields(x)
        i3 = float(models["E"].observables(x)["i3"].real * n)
        scans[name] = {
            "time_internal_commutator_norms": np.linalg.norm(comm(matrices[0], matrices[4:]), axis=(1, 2)).tolist(),
            "wave11": {k: archived[name][k] for k in ("phase_at_pos_0p1", "cubic_c3_im_log_pf",
                                                    "lorentzian_cubic_c3_log_pf")},
            "i3_wave11_normalization": i3, **phase_curves,
        }
    seeds = {}
    for name in ("N4_S2_4_X0_nonzero_6D_flux", "N6_X0_coupled_H_chiral_6D"):
        x = backgrounds[name]
        seeds[name] = {
            f"{sig}_omega_{omega}": slice_stationary(
                Model(n=int(name[1]), signature=sig, omega=omega,
                      mass2=1, temporal_source=0.0), 0.65*x)
            for omega in (0.0, 0.35) for sig in ("E", "L")
        }
    return {"algebra": controls, "wave11_replay": scans,
            "projected_saddles": seeds, "pure_euclidean_polarised_bosonic_spheres": bosonic_spheres(0.35)}
