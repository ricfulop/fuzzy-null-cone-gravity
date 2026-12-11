"""Finite-regulator controls for Wave 56. Run with one process and two BLAS threads."""
import csv
import json
import math
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigvalsh, svdvals

import kernel as ik
import toy

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
TOL = 1e-10
MASSIVE_TRIANGLE_NORMALIZATION = 15 * math.pi / 4


def opnorm(matrix):
    return float(svdvals(matrix)[0])


def hermitian(matrix):
    return (matrix + matrix.conj().T) * 0.5


def symmetric_parts(matrix):
    return hermitian(matrix), hermitian(-1j * matrix)


def cayley(k):
    identity = np.eye(len(k))
    return 2 * np.linalg.solve(identity - 1j * k, identity) - identity


def factor(gram):
    values, vectors = np.linalg.eigh(gram)
    if np.min(values) < -TOL:
        raise ValueError("negative tree absorption")
    return (vectors * np.sqrt(np.maximum(values, 0))) @ vectors.conj().T


def dilation(real, gram):
    b = factor(gram)
    k = np.block([[real, b.conj().T], [b, np.zeros_like(real)]])
    return cayley(k), b


def norm_excess(s):
    return max(0.0, opnorm(s) - 1)


def complex_rows(a):
    return np.stack((a.real, a.imag), axis=-1).tolist()


def blocks_at(alpha):
    c = ik.project_partial_waves(alpha, level=1)
    f = ik.project_partial_waves(alpha, level=2)
    ref = ik.project_partial_waves(alpha, level=2, spectral_order=64) if alpha == 2.5 else f
    rows = []
    for (_, _, coarse, _), (_, _, born, box), (sector, j, tree64, _) in zip(
            toy._partial_wave_blocks(c), toy._partial_wave_blocks(f), toy._partial_wave_blocks(ref), strict=True):
        real, gram = symmetric_parts(born)
        cut = born.conj().T @ born
        _, box_im = symmetric_parts(box)
        s, b = dilation(real, gram)
        n = len(real)
        sel, sin = s[:n, :n], s[n:, :n]
        tel = (sel - np.eye(n)) / (2j)
        flux = sin.conj().T @ sin
        optical = np.eye(n) - sel.conj().T @ sel
        eig = eigvalsh(gram)
        rows.append(dict(alpha=alpha, sector=sector, two_j=j, dimension=n,
                         tree_min=float(eig[0]), tree_max=float(eig[-1]), gram_rank=int(np.count_nonzero(eig > TOL)),
                         cut_norm=opnorm(cut), cut_min=float(eigvalsh(cut)[0]),
                         cut_drift=opnorm(cut - coarse.conj().T @ coarse) / max(1.0, opnorm(cut)),
                         spectral64_tree_drift=opnorm(tree64 - born) / max(1.0, opnorm(tree64)),
                         control_deficit=float(eigvalsh(box_im - cut)[0]),
                         control_b0_cayley_norm_excess=norm_excess(cayley(real)),
                         dilation_flux_min=float(eigvalsh(flux)[0]),
                         dilation_elastic_norm=opnorm(sel), dilation_norm_excess=norm_excess(sel),
                         gram_error=opnorm(b.conj().T @ b - gram),
                         optical_error=opnorm(optical - flux),
                         transition_t_error=opnorm(hermitian(-1j * tel) - tel.conj().T @ tel - flux / 4),
                         unitarity_error=opnorm(s.conj().T @ s - np.eye(2 * n)),
                         retained_cut=complex_rows(cut), fake_channel_B=complex_rows(b)))
    return rows


def angular_test(alpha, rows):
    """Forward exact solid-angle cut in one scalar helicity sector, and pole control."""
    th, omt, wz = ik.angle_quadrature_rule(alpha, 3)
    at, au = alpha * th, alpha * omt
    mu2 = ik.DEFAULT_MU2
    dv = ik.smear_cinf(alpha, th, omt, spectral_order=64 if alpha == 2.5 else 24)
    amp = alpha**4 * (1 / ((alpha - mu2) * (at + mu2) * (au + mu2)) + dv / (alpha * at * au))
    full = float(wz @ (abs(amp)**2) / (64 * math.pi))
    truncated = 32 * math.pi * sum((row["two_j"] + 1) * row["cut_norm"]
                                  for row in rows if row["sector"] == "hh_pp")
    # Identical-particle weight 1/2 and two equal leading forward/backward poles.
    transverse = alpha**3 / (16 * math.pi * mu2)
    return dict(alpha=alpha, full_angle_hhpp_forward=full, truncated_hhpp_forward=truncated,
                transverse_pole_forward=transverse, truncated_fraction=truncated / full,
                transverse_relative_difference=abs(transverse / full - 1))


ROUTES = {
    "hh_pp": "hh_pm", "hh_pm": "hh_pp", "gg_pp": "gg_pm", "gg_pm": "gg_pp",
    "psipsi_pp": "psipsi_pm", "psipsi_pm": "psipsi_pp",
    "hg_pp": "hg_pm", "hg_pm": "hg_pp", "hpsi_32": "hpsi_52", "hpsi_52": "hpsi_32",
    "gpsi_12": "gpsi_32", "gpsi_32": "gpsi_12",
    "hh_to_gg_pm": "h+g+ -> g+h+",
    "hh_to_psi_pm": "h+psi+ -> psi+h+",
    "gg_to_psi_pm": "g+psi+ -> psi+g+",
}


def pole_cut(s, q2, mu2, spherical):
    """Im M from the exact angular scalar pole model or its transverse approximation."""
    base = mu2 * (1 + mu2 / s) if spherical else mu2
    ratio = q2 / (4 * base)
    r = math.sqrt(ratio / (1 + ratio))
    integral = math.atanh(r) / (base * math.sqrt(ratio * (1 + ratio))) if ratio else 1 / base
    return s**3 * integral / (16 * math.pi)


def dispersion_control():
    """Even fixed-t kernel on a separated, truncated positive pole spectral control.

    The lower endpoint is deliberately above the sample where both s and u
    two-particle massless cuts can be open. Endpoints vary only in the UV.
    """
    q2, mu2, nu0, nu = 0.01, 0.001, 0.02, 0.5
    source = lambda d: pole_cut(d + q2 / 2, q2, mu2, True)
    rows = []
    for upper in (2.0, 4.0, 8.0, 16.0, 32.0):
        values = []
        for tolerance in (1e-8, 1e-11):
            regular = lambda d: 2 * nu**2 * source(d) / (math.pi * d * (d + nu))
            pv, error = quad(regular, nu0, upper, weight="cauchy", wvar=nu,
                             epsabs=tolerance, epsrel=tolerance, limit=200)
            values.append((pv, error))
        real, err = values[-1]
        rows.append(dict(uv_endpoint=upper, real=real, imaginary=source(nu), error_estimate=err,
                         dual_quadrature_abs_drift=abs(real - values[0][0]), c2_bracket=[real - nu**2, real + nu**2]))
    return dict(q2=q2, mu2=mu2, nu=nu, cut_start=nu0, rows=rows)


def triangle_control():
    """Independent Schwarzschild turning-point control, also checks the 2D triangle transform."""
    f = lambda theta: 1 + math.sin(theta)**2 / (1 + math.sin(theta))
    i1 = quad(f, 0, math.pi / 2, epsabs=1e-13)[0]
    i2 = quad(lambda theta: f(theta)**2, 0, math.pi / 2, epsabs=1e-13)[0]
    deflection = 2 * i1 + 3 * i2
    rows = []
    for eps in (0.01, 0.001, 0.0001, 0.00001, 0.000001):
        # Fourier transform of exp(-eps |q|)/|q| at b=1 via the Bessel Laplace transform.
        # The pole coefficient from the published GR amplitude is independent of the geodesic integral.
        phase_coefficient = MASSIVE_TRIANGLE_NORMALIZATION / math.hypot(1, eps)
        rows.append(dict(regulator_times_inverse_b=eps, geodesic_coefficient=deflection,
                         fourier_gr_matched_coefficient=phase_coefficient,
                         fourier_relative_error=abs(phase_coefficient / MASSIVE_TRIANGLE_NORMALIZATION - 1)))
    return dict(geodesic_coefficient=deflection, target=MASSIVE_TRIANGLE_NORMALIZATION,
                relative_error=abs(deflection / MASSIVE_TRIANGLE_NORMALIZATION - 1),
                physical_ncqg_triangle_coefficient=None, rows=rows)


def horner_test():
    rows = []
    with mp.workdps(60):
        for x0 in (0.51, 0.997, 1.003, 1.55, 2.25, 10.123, 1000.45):
            for epsilon in (1e-9, 1e-6, 1e-4, 1e-3):
                if epsilon > 0.1 * abs(x0 - round(x0)):
                    continue
                x, h = mp.mpf(x0), mp.mpf(epsilon)
                v = mp.fprod(mp.gamma(1 - w) / mp.gamma(1 + w) for w in (x, -h, h - x))
                value = float((v - 1) / (x * h * (x - h)))
                actual = float(ik._vm1_over_xyz_reflection(np.array([x0]), np.array([epsilon]))[0])
                rows.append(dict(x=x0, epsilon=epsilon, expected=value, actual=actual,
                                 relative_error=abs(actual / value - 1)))
    return rows


def sector_matrices(values):
    coupled = ik.coupled_matrix(values[None, :])[0]
    return [np.array([[values[i]]]) for i in ik.SINGLE_IDX] + [coupled]


def toy_dilation_stencil(tree, remainder, energy):
    """Compare arbitrary unitary extensions of the same elastic toy input."""
    elastic = []
    full = []
    for tree_col, rem in zip(tree, remainder, strict=True):
        current_elastic, current_full = [], []
        for h, tree_block in zip(sector_matrices((tree_col + rem).real),
                                 sector_matrices(tree_col), strict=True):
            _, gram = symmetric_parts(tree_block)
            # A negative b-space Gram would exclude even this pointwise dilation.
            if float(eigvalsh(gram)[0]) < -TOL:
                return None
            s, _ = dilation(h, gram)
            current_elastic.append(cayley(h))
            current_full.append(s)
        elastic.append(current_elastic)
        full.append(current_full)
    step1, step2 = ik.FD_STEPS
    el_min, full_min, rotated_min, max_gram_weight = [], [], [], []
    for c, lo, hi, flo, fhi in zip(*elastic, strict=True):
        dq = c.conj().T @ ((4 * (fhi - flo) / (2 * step2) - (hi - lo) / (2 * step1)) / (3j * energy))
        el_min.append(float(eigvalsh(hermitian(dq))[0]))
    for c, lo, hi, flo, fhi in zip(*full, strict=True):
        dq = hermitian(c.conj().T @ ((4 * (fhi - flo) / (2 * step2) - (hi - lo) / (2 * step1)) / (3j * energy)))
        projector = np.diag(np.repeat([0.0, 1.0], len(c) // 2))
        connection = hermitian(c.conj().T @ projector @ c - projector)
        full_min.append(float(eigvalsh(dq)[0]))
        rotated_min.append(float(eigvalsh(dq + 100 / energy * connection)[0]))
        max_gram_weight.append(opnorm(connection))
    return dict(elastic_cayley_delay=min(el_min), toy_dilation_delay=min(full_min),
                alternative_completion_delay=min(rotated_min), max_connection_norm=max(max_gram_weight),
                toy_dilation_elastic_norm=max(opnorm(s[:len(s)//2, :len(s)//2]) for s in full[0]))


def anchor_rows(alpha):
    refined = alpha == 2.5
    mesh = ((96, 10, 96, 1e-12), (96, 20, 192, 1e-14)) if refined else (
        (24, 8, 48, 1e-10), (48, 10, 96, 1e-12))
    orders = (64, 64) if refined else (16, 32)
    if alpha in (0.5, 1.0):
        mesh = ((48, 10, 96, 1e-12), (64, 10, 128, 1e-13))
        orders = (48, 64)
    low, high = [toy._evaluate_mesh_triplet(alpha, *toy.composite_r_rule(*rule), order)
                 for rule, order in zip(mesh, orders, strict=True)]
    rows = []
    for mass, (tree, planar, crossed, d2, _, energy) in high.items():
        tree_c, planar_c, crossed_c = low[mass][:3]
        drifts = [np.max(np.abs(f[0] - c[0]) / np.maximum(1.0, np.abs(f[0])), axis=1)
                  for f, c in ((tree, tree_c), (planar, planar_c), (crossed, crossed_c))]
        planar_rem = [bb - toy._iteration_sq(born) for bb, born in zip(planar, tree, strict=True)]
        crossed_rem = [bb - toy._iteration_sq(born) for bb, born in zip(crossed, tree, strict=True)]
        planar_phase = [t + b for t, b in zip(tree, planar_rem, strict=True)]
        crossed_phase = [t + b for t, b in zip(tree, crossed_rem, strict=True)]
        p_delay, _, p_valid = toy._prefactor_delay(tree, crossed_rem, energy)
        p_logs = toy._prefactor_log_norm(tree[0], crossed_rem[0])
        planar_delays = toy._phase_delay(planar_phase, energy)[0]
        sym_delays = toy._phase_delay(crossed_phase, energy)[0]
        planar_logs = toy._max_exp_log_norm(planar_phase[0])
        sym_logs = toy._max_exp_log_norm(crossed_phase[0])
        for i, impact in enumerate(toy.BOX_B_OVER_RS):
            dilation_result = toy_dilation_stencil([v[i] for v in tree], [v[i] for v in crossed_rem], energy)
            ratios = crossed_rem[0][i, :toy.NCH].real / d2[0][i]
            rows.append(dict(alpha=alpha, mass=mass, impact=int(impact), energy=energy,
                             radial_low=mesh[0][0] * sum(mesh[0][1:3]), radial_high=mesh[1][0] * sum(mesh[1][1:3]),
                             spectral_low=orders[0], spectral_high=orders[1],
                             tree_drift=float(drifts[0][i]), planar_toy_drift=float(drifts[1][i]),
                             symmetric_toy_drift=float(drifts[2][i]),
                             planar_delay=float(planar_delays[i]), planar_log_norm_squared=float(planar_logs[i]),
                             symmetric_delay=float(sym_delays[i]), symmetric_log_norm_squared=float(sym_logs[i]),
                             prefactor_delay=float(p_delay[i]) if p_valid[i] else None,
                             prefactor_log_norm_squared=float(p_logs[i]),
                             toy_minus_wave49_ratio_min=float(np.min(ratios - 1)),
                             toy_abs_over_wave49_ratio_min=float(np.min(abs(ratios))),
                             toy_abs_over_wave49_ratio_max=float(np.max(abs(ratios))),
                             physical_elastic_delay=None, physical_inelastic_delay=None,
                             physical_elastic_norm=None, physical_inelastic_norm=None,
                             **(dilation_result if dilation_result is not None else dict(elastic_cayley_delay=None,
                                  toy_dilation_delay=None, alternative_completion_delay=None,
                                  max_connection_norm=None, toy_dilation_elastic_norm=None))))
    return rows


def dump(name, value):
    (RESULTS / name).write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def table(name, rows):
    with (RESULTS / name).open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    blocks, angular, anchors = [], [], []
    for alpha in toy.BOX_ALPHAS:
        rows = blocks_at(alpha)
        blocks.extend(rows)
        angular.append(angular_test(alpha, rows))
        print(f"stage=angular completed={len(blocks)}/517", flush=True)
    dump("block_matrices.json", [dict(alpha=r["alpha"], sector=r["sector"], two_j=r["two_j"],
                                     retained_cut=r.pop("retained_cut"), gram_factor=r.pop("fake_channel_B"))
                                 for r in blocks])
    table("blocks.csv", blocks)
    dump("cut_controls.json", dict(forward=angular, crossing_routes=ROUTES, dispersion=dispersion_control()))
    triangle = triangle_control()
    table("triangle.csv", triangle.pop("rows"))
    dump("triangle.json", triangle)
    dump("horner.json", horner_test())
    for alpha in toy.BOX_ALPHAS:
        anchors.extend(anchor_rows(alpha))
        print(f"stage=anchors completed={len(anchors)}/220", flush=True)
    table("anchors.csv", anchors)


if __name__ == "__main__":
    main()
