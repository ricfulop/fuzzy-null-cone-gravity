"""A smoothly windowed forward Hankel phase of the pinned Wave 47 amplitude."""
from functools import lru_cache
from math import pi, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import expm
from scipy.special import betaln, jv, k0

from verdict import DESIGN

HERE = Path(__file__).resolve().parent
W47 = HERE.parent / "wave47_fermionscat_r2_clean_sm48_w261r2"
sys.path[:0] = [str(HERE), str(HERE / "inputs"), str(W47)]
import model as W  # noqa: E402
import w46_amp as UV  # noqa: E402

CHANNELS = DESIGN["u1"]["channels"]
PAIRS = ("hh_to_gg_pm", "hh_to_psi_pm", "gg_to_psi_pm")
DIAGONAL = [CHANNELS.index(n) for n in ("hh_pm", "gg_pm", "psipsi_pm")]
ORDERS = [(abs(W.CHANNELS[n][0] - W.CHANNELS[n][1]) // 2) for n in PAIRS]
GN = 1 / (8*pi)
M_REF = W.M_SMG / W.MP_GEV
SPECIES = DESIGN["u2"]["species_mass_over_mp"]


def _regge_pole_coefficient(n, theta):
    """Residue in x = alpha/u of the unsmeared gamma ratio at x = n."""
    ay = n * theta
    az = n * (1 - theta)
    logmag = np.log(ay * az / (n*pi*pi)) + 2*betaln(ay, az)
    return -np.exp(logmag) * UV.sinpi(ay)**2


def _bare_regge_minus_one(x, theta):
    ay = x * theta
    az = x * (1-theta)
    mag = np.exp(np.log(ay * az / (x*pi)) + 2*betaln(ay, az))
    sa, ca = UV.sinpi(ay), UV.cospi(ay)
    sx, cx = UV.sinpi(x), UV.cospi(x)
    out = mag * (sa*ca - (cx/sx)*sa**2) - 1
    small = x[:, 0] <= 0.5
    if np.any(small):
        xs, ys, zs = x[small], ay[small], az[small]
        out[small] = xs*ys*zs * UV.vm1_over_xyz(xs, ys, zs)
    return out


def smear(alpha, theta, n):
    """Integrate V-1 over the B profile, with pole subtraction in x=alpha/u.

    Each panel is contained in the Voronoi interval of one integer. Subtract
    the residue of the weighted gamma ratio analytically and restore its
    finite-interval PV logarithm and physical upper-edge imaginary part.
    """
    left, right = alpha/2, alpha
    integers = np.arange(max(1, int(left+0.5)), max(1, int(right+0.5))+1, dtype=float)
    splits = np.r_[left, integers[:-1]+0.5, right]
    gx, gw = UV.gl(n)
    result = np.zeros(len(theta), dtype=complex)
    for j in range(0, len(integers), 32):
        centers = integers[j:j+32, None]
        lo, hi = splits[j:j+len(centers), None], splits[j+1:j+len(centers)+1, None]
        half = (hi-lo)/2
        x = lo + half*(1+gx)
        x = np.where(x == centers, np.nextafter(x, np.inf), x)
        v = alpha/x
        w = UV.weight(v, "b") * alpha/x**2
        values = w[..., None] * _bare_regge_minus_one(x.reshape(-1, 1), theta).reshape(*x.shape, -1)
        # The first panel can start far below its integer, e.g. alpha < 1/2.
        use = ((centers >= lo-0.4) & (centers <= hi+0.4))[:, 0]
        if np.any(use):
            c = centers[use]
            v_res = alpha/c
            res = UV.weight(v_res, "b") * alpha/c**2 * _regge_pole_coefficient(c, theta)
            # A weight zero on the integration boundary kills the PV logarithm there.
            dl, dh = lo[use]-c, hi[use]-c
            active = (dl[:, 0] != 0) & (dh[:, 0] != 0)
            logs = np.zeros((len(c), 1), dtype=complex)
            logs[active] = np.log(np.abs(dh[active] / dl[active]))
            logs[(dl[:, 0] < 0) & (dh[:, 0] > 0)] -= 1j*pi
            values[use] -= res[:, None, :] / (x[use]-c)[..., None]
            result += np.sum(logs * res, axis=0)
        result += np.einsum("ij,ijk->k", half*gw, values)
    return result


@lru_cache(maxsize=6)
def momentum_rule(order):
    """Fixed, infinitely differentiable forward window, in q/sqrt(s)."""
    nodes, weights = UV.gl(order)
    rmax = 1/sqrt(2)
    r = rmax*(nodes+1)/2
    theta = r*r
    taper = np.exp(1 - 1/(1-2*theta))
    return r, theta, rmax*weights*r*taper/2


def kernel(alpha, order=128, spectral_order=16):
    """Hankel integrands after extracting the Einstein pole analytically."""
    r, theta, w = momentum_rule(order)
    at, au = alpha*theta, alpha*(1-theta)
    s, t, u = alpha, -at, -au
    dv = smear(alpha, theta, spectral_order)
    fuv = dv/(s*at*au)
    pole, box, contact, _ = W.kernel_parts(s, t, u, {"v_smear": 1+dv}, W.B)
    p = np.array([W.polynomial(name, s, at, au) for name in CHANNELS + list(PAIRS)])
    # Stable algebraic subtraction of s^2/(q^2+mu^2) on all diagonal channels.
    diagonal = s*s/(at+W.MU2)
    high = p[:len(CHANNELS)] / s**4
    correction = (high-1) + (1/(1-W.MU2/s)-1) * high
    correction += high/(1-W.MU2/s) * (at-W.MU2)/(s+W.MU2-at)
    a = p * fuv
    a[:len(CHANNELS)] += diagonal * correction
    a[len(CHANNELS):] += p[len(CHANNELS):] * pole
    for ch in ("gg_pp", "gg_pm", "psipsi_pp", "psipsi_pm"):
        invariant = s if ch.endswith("pp") else u
        a[CHANNELS.index(ch)] += invariant**2 * (75/(8 if ch.startswith("gg") else 16)) * contact
    return r*sqrt(alpha), a*w/(8*pi), p*box*w/(8*pi)


def phases(alpha, mass, b, order=128, spectral_order=16, integrands=None):
    """Input b in inverse reduced Planck units, mass in reduced Planck units."""
    q, a, bb = kernel(alpha, order, spectral_order) if integrands is None else integrands
    b_m = np.atleast_1d(b)*mass
    z = b_m[:, None]*q
    x = mass*mass
    linear, loop = np.empty((2, len(z), len(CHANNELS)+len(PAIRS)), dtype=complex)
    j0 = jv(0, z)
    linear[:, :len(CHANNELS)] = j0 @ a[:len(CHANNELS)].T
    loop[:, :len(CHANNELS)] = j0 @ bb[:len(CHANNELS)].T
    linear[:, :len(CHANNELS)] += (GN*alpha*k0(sqrt(W.MU2)*b_m))[:, None]
    for offset, order in enumerate(ORDERS, len(CHANNELS)):
        j = jv(order, z)
        linear[:, offset] = j @ a[offset]
        loop[:, offset] = j @ bb[offset]
    return x*linear + x*x*loop


def coupled(values):
    block = np.zeros((len(values), 3, 3), dtype=values.dtype)
    for i, column in enumerate(DIAGONAL):
        block[:, i, i] = values[:, column]
    for k, (i, j) in enumerate(((0, 1), (0, 2), (1, 2)), len(CHANNELS)):
        block[:, i, j] = block[:, j, i] = values[:, k]
    return block


def margin(values):
    return np.column_stack((values[:, :len(CHANNELS)], np.linalg.eigvalsh(coupled(values))[:, 0]))


def contraction(phase):
    blocks = coupled(phase)
    svals = np.array([np.linalg.svd(expm(2j*p), compute_uv=False)[0] for p in blocks])
    sing_excess = np.column_stack((np.expm1(-4*phase[:, :len(CHANNELS)].imag), svals**2-1))
    scaled = margin(phase.imag)/np.maximum(1.0, np.max(np.abs(phase), axis=1))[:, None]
    return sing_excess, np.min(scaled)


def radius(e):
    return 2*GN*e


def alpha_ladder():
    edges = np.array(DESIGN["u1"]["boundary_alphas"])
    offsets = np.r_[np.linspace(-0.02, 0.02, 17), [-0.0001, +0.0001]]
    anchored = (edges[:, None]*(1+offsets)).ravel()
    return np.unique(np.r_[np.geomspace(0.0001, 1000, 105), anchored, (0.01/M_REF)**2,
                           (0.01/SPECIES)**2, (0.01/(20/sqrt(1000)))**2])


def impact_ladder():
    return np.unique(np.r_[np.geomspace(1, 10, 64), 1+np.geomspace(1e-8, 0.01, 14)])


def run(progress):
    eta = impact_ladder()
    rows, quadrature, boundary, anchor_profiles = [], [], [], []
    for idx, alpha in enumerate(alpha_ladder(), 1):
        h, fine_h = DESIGN["u1"]["relative_difference_steps"]
        factors = (1., 1-h, 1+h, 1-fine_h, 1+fine_h)
        parts = [kernel(alpha*f*f) for f in factors]
        for mass in (M_REF, SPECIES, 20/sqrt(1000)):
            e = mass*sqrt(alpha)
            b = radius(e)*eta
            vals = [phases(alpha*f*f, mass, b, integrands=p) for f, p in zip(factors, parts)]
            center, l, r, fl, fr = vals
            raw = (r.real-l.real)/(2*h*e)
            measured = (fr.real-fl.real)/(2*fine_h*e)
            delay = margin(measured)
            # Weyl's eigenvalue perturbation bound for the finite-difference refinement.
            diff = measured-raw
            err = np.column_stack((np.abs(diff[:, :len(CHANNELS)]),
                                   np.max(np.abs(np.linalg.eigvalsh(coupled(diff))), axis=1)))
            excess, absorp = contraction(center)
            if alpha in DESIGN["u1"]["boundary_alphas"]:
                anchor_profiles.append(dict(alpha=float(alpha), mass=mass, delay=delay.tolist(),
                                            singular_excess=excess.tolist()))
            rows.append([float(alpha), mass, e, len(b), float(np.min(b/radius(e))),
                         float(np.max(b/radius(e))), np.min(delay, axis=0).tolist(),
                         float(np.min(delay-err)), np.max(excess, axis=0).tolist(), float(absorp)])
            if alpha in DESIGN["u1"]["boundary_alphas"]:
                left_slope = (center.real-fl.real)/(fine_h*e)
                right_slope = (fr.real-center.real)/(fine_h*e)
                scale = np.maximum(1, np.maximum(np.abs(left_slope), np.abs(right_slope)))
                record = dict(alpha=float(alpha), points=len(b),
                              phase_gap_scaled=float(np.max(np.abs(fr-fl)/np.maximum(1, np.abs(center)))),
                              one_sided_slope_gap_scaled=float(np.max(np.abs(left_slope-right_slope)/scale)))
                if mass == M_REF:
                    boundary.append(record)
                else:
                    for key in ("phase_gap_scaled", "one_sided_slope_gap_scaled"):
                        boundary[-1][key] = max(boundary[-1][key], record[key])
            if mass != M_REF and (idx % 20 == 0 or alpha in DESIGN["u1"]["boundary_alphas"] or alpha == 1000):
                finer = phases(alpha, mass, b, order=256, spectral_order=32)
                quadrature.append(float(np.max(np.abs(finer-center)/np.maximum(1, np.abs(finer)))))
        progress("eikonal", idx, of=len(alpha_ladder()), unit="energies",
                 m={"min_delay": min(min(row[6]) for row in rows[-3:]),
                    "excess": max(max(row[8]) for row in rows[-3:])})
    summary = dict(size=sum(row[3] for row in rows), near_horizon=sum(row[4] <= 1+1e-12 for row in rows),
                   alpha_min=rows[0][0], alpha_max=rows[-1][0],
                   energy_min=min(r[2] for r in rows if r[2] >= 0.01*(1-1e-12)),
                   energy_max=max(r[2] for r in rows), min_b_over_rs=min(r[4] for r in rows),
                   max_b_over_rs=max(r[5] for r in rows), channels=CHANNELS,
                   block_size=coupled(np.zeros((1, len(CHANNELS)+len(PAIRS)))).shape[-1],
                   min_delay_by_mode=np.min([row[6] for row in rows], axis=0).tolist(),
                   min_delay_minus_fd_error=min(row[7] for row in rows),
                   max_singular_excess_by_mode=np.max([row[8] for row in rows], axis=0).tolist(),
                   min_absorption_scaled=min(row[9] for row in rows))
    pm = pm_check()
    return dict(grid=summary, boundary=boundary, quadrature_errors=quadrature, impact_ratios=eta.tolist(),
                anchor_profiles=anchor_profiles, pm=pm,
                row_fields=["alpha", "mass", "energy", "impact_points", "min_b_over_rs", "max_b_over_rs",
                            "min_delay_by_mode", "min_delay_minus_fd_error", "max_singular_excess_by_mode",
                            "min_absorption_scaled"], rows=rows,
                spin_anchor=spin_anchor(), pm_scaled_errors=pm["scaled_errors"], control=negative_control(),
                annihilation=annihilation_check())


def spin_anchor():
    alpha, two_j = 32., DESIGN["u1"]["breakdown_two_j"]
    e = M_REF*sqrt(alpha)
    b = (two_j+1)/e
    x = M_REF*M_REF
    def projection(level):
        waves = W.waves(alpha, W.B, level=level, limit=two_j)
        return {n: x*v[0]+x*x*v[1] for n, j, v in W.blocks(waves) if j == two_j}
    low, high = projection(1), projection(3)
    minima = {n: np.linalg.eigvalsh(W.unitarity(v))[0] for n, v in high.items()}
    winner = min(minima, key=minima.get)
    discrepancy = abs(minima[winner]-np.linalg.eigvalsh(W.unitarity(low[winner]))[0])
    single = phases(alpha, M_REF, b, order=256, spectral_order=32)
    delta = coupled(single)[0]
    eik_coupled = (expm(2j*delta)-np.eye(3))/(2j)
    t_eik = (eik_coupled if winner == "coupled"
             else np.expm1(2j*single[0, CHANNELS.index(winner)])/(2j))
    mismatch = np.linalg.norm(np.atleast_2d(t_eik)-high[winner], 2)/np.linalg.norm(high[winner], 2)
    return dict(alpha=alpha, two_j=two_j, b_over_rs=b/radius(e), winner=winner,
                born_min=float(minima[winner]), born_quadrature_error=float(discrepancy),
                eikonal_max_singular_excess=float(np.max(contraction(single)[0])),
                phase_matching_error=float(mismatch), born_coupled_norm=float(np.linalg.norm(high["coupled"], 2)),
                eikonal_coupled_norm=float(np.linalg.norm(eik_coupled, 2)))


def pm_check():
    # Scale the coupling at fixed dimensionless alpha and M*b. An independently
    # computed Einstein benchmark uses the leading pole, massless classical
    # 2PM zero, and the ACV/DHRV 3PM phase, 2 G^3 s^2/b^2.
    alpha, b_m = 0.4, 100.0
    x = np.array([0.04, 0.09, 0.16, 0.25, 0.36, 0.49])
    vals = [phases(alpha, sqrt(x0), b_m/sqrt(x0), order=256)[0, 0].real for x0 in x]
    measured, *_ = np.linalg.lstsq(x[:, None]**np.arange(1, 4), vals, rcond=None)
    expected = np.array([GN*alpha*k0(sqrt(W.MU2)*b_m), 0., 2*GN**3*alpha**2/b_m**2])
    scale = np.abs(expected[[0, 0, 2]])
    return dict(alpha=alpha, b_times_m=b_m, fitted=measured.tolist(), reference=expected.tolist(),
                scaled_errors=(np.abs(measured-expected)/scale).tolist())


def negative_control():
    mass, e = SPECIES, SPECIES*sqrt(10)
    b = radius(e)*1.01
    h = 0.0001*e
    nominal = [phases((ep/mass)**2, mass, b).real for ep in (e-h, e+h)]
    # Phenomenological dimensionless mixed-curvature phase. A literal 4D
    # Gauss–Bonnet insertion is topological; this tests the detector only.
    helicity_odd = np.zeros(nominal[0].shape[1])
    helicity_odd[CHANNELS.index("hh_pp")] = -1
    helicity_odd[CHANNELS.index("hh_pm")] = 1
    modified = [row + ep**2*(radius(e)/b)**2*100*helicity_odd
                for row, ep in zip(nominal, (e-h, e+h))]
    return dict(frequency_step=h, original_delay=float(np.min(margin((nominal[1]-nominal[0])/(2*h)))),
                injected_delay=float(np.min(margin((modified[1]-modified[0])/(2*h)))))


def annihilation_check():
    """Keep the W47 scalar–Weyl–vector rank-one J=2 benchmark separate."""
    v = np.array([1., -sqrt(3), 2*sqrt(3)])
    reference = -np.outer(v, v)
    # The signed cycle and singular spectrum are evaluated directly.
    return dict(matrix=reference.tolist(), singular_values=np.linalg.svd(reference, compute_uv=False).tolist(),
                signed_cycle=float(reference[0, 1]*reference[1, 2]*reference[2, 0]))
