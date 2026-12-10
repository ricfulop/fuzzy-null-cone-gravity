"""Physical mass-basis and spurion checks for the VL sector."""
from math import exp, log, pi, sqrt

import numpy as np

GF = 1.1663788e-5


def ckm():
    s12, s23, s13 = 0.22501, 0.04183, 0.003732
    c12, c23, c13 = (sqrt(1-s*s) for s in (s12, s23, s13))
    phase = np.exp(1.147j)
    r12 = [[c12, s12, 0], [-s12, c12, 0], [0, 0, 1]]
    r23 = [[1, 0, 0], [0, c23, s23], [0, -s23, c23]]
    r13 = [[c13, 0, s13/phase], [0, 1, 0], [-s13*phase, 0, c13]]
    return np.asarray(r23) @ np.asarray(r13) @ np.asarray(r12)


def unit_width(m, mq, mb, vector, charged=False):
    rq, rb = (mq/m)**2, (mb/m)**2
    momentum = sqrt(max(0, (1-rq-rb)**2-4*rq*rb))
    spin = (1-rq)**2 + rb*(1+rq-2*rb) if vector else 1+6*rq-rb+rq*rq-rq*rb
    return m * (2 if charged else 1) * momentum * spin / (64*pi)


def widths(yukawa, partial):
    matrix = (yukawa * np.asarray(partial)) @ yukawa.conj().T
    return np.linalg.eigvalsh(matrix)


def correction(light, mass, yukawa, right):
    m = np.diag(np.asarray([*light, mass, mass], complex))
    vev = (sqrt(2)*GF)**(-0.5) / sqrt(2)
    if right:
        m[3:, :3] = vev*yukawa
    else:
        m[:3, 3:] = vev*yukawa.conj().T
    left, singular, right_h = np.linalg.svd(m)
    rotation = right_h.conj().T if right else left
    light_vectors = rotation[3:, np.argsort(singular)[:3]]
    return light_vectors.conj().T @ light_vectors


def qcd(const, scale):
    mt, mb, mz = (const[k] for k in ("m_t_2sigma", "m_b", "m_Z"))
    low = const["mu_had_GeV"]

    def inv(mu, nf, start, value):
        return value + (11-2*nf/3)*log(mu/start)/(2*pi)

    at_t = inv(mt, 5, mz, 1/const["alpha_s_MZ"])
    at_b = inv(mb, 5, mz, 1/const["alpha_s_MZ"])
    at_m = inv(scale, 6, mt, at_t)
    at_low = inv(low, 4, mb, at_b)
    return exp(sum(6/(33-2*nf)*log(lo/hi)
                   for nf, hi, lo in ((6, at_m, at_t), (5, at_t, at_b), (4, at_b, at_low))))


def evaluate(ev, gate):
    p, rge = ev["parameters"], ev["rge"]
    d, q = rge["M_D"], rge["M_Q"]
    v = ckm()
    yn = p["y_mix"]
    down = yn*v[[2, 0], :]
    quarks_u, quarks_d = (0.00216, 1.273, 172.57), (0.0047, 0.0935, 4.18)
    basis = np.eye(3, dtype=complex)[[2, 1], :]
    xd = correction(quarks_d, d, down, False)
    hb = gate["charm_fcnc_constants"]["hbar_GeV_s"]
    # Charged D vertices are expressed in the up mass basis.
    neutral = [unit_width(d, m, 91.1876, True) + unit_width(d, m, 125.20, False) for m in quarks_d]
    d_matrix = ((down * neutral) @ down.conj().T) + np.diag([
        unit_width(d, quarks_u[i], 80.3692, True, True) * yn**2 for i in (2, 0)
    ])
    d_widths = np.linalg.eigvalsh(d_matrix)
    gl, gr = -0.5+0.23129/3, 0.23129/3
    r_b = 0.21629
    rb_bound = 2*0.00066 / abs(r_b*(1-r_b)*2*gl/(gl*gl+gr*gr))
    channels_d = {"K0": abs(xd[0, 1])/1.5e-4, "Bd": abs(xd[0, 2])/4e-4,
                  "Bs": abs(xd[1, 2])/2e-3, "Rb": abs(xd[2, 2])/(2*rb_bound)}
    modes = {}
    rotations = {"up_mass_aligned": basis, "ckm_columns": v[:, [2, 1]].T}
    rng = np.random.default_rng(431)
    for i in range(24):
        unitary, _ = np.linalg.qr(rng.standard_normal((3, 3)) + 1j*rng.standard_normal((3, 3)))
        rotations[f"unitary_{i:02}"] = basis @ unitary
    for name, orientation in rotations.items():
        y_q = yn*orientation
        xu = correction(quarks_u, q, y_q, True)
        qw = widths(y_q, [unit_width(q, m, 80.3692, True, True) for m in quarks_u])
        qu = widths(y_q, [unit_width(q, m, 91.1876, True) + unit_width(q, m, 125.20, False)
                          for m in quarks_u])
        eigen = [min(qw[0], qu[0]), max(qw[1], qu[1])]
        modes[name] = {
            "q_sv": np.linalg.svd(y_q, compute_uv=False).tolist(),
            "q_widths_GeV": [float(w) for w in eigen],
            "n_stable_Q": sum(bool(w <= 0) for w in eigen),
            "tau_Q_s": float(hb/min(eigen)),
            "Z_cu_C1_GeV_m2": float(GF/sqrt(2)*abs(xu[0, 1])**2),
            "ratio_channels": {**{k: float(x) for k, x in channels_d.items()},
                               "D0": float(abs(xu[0, 1])/1e-4),
                               "tR": float(abs(xu[2, 2])/0.02)},
        }
    const = gate["charm_fcnc_constants"]
    m1, m2 = p["M_Phi1"], p["M_Phi2"]
    y1, y2 = p["y_u_Phi"]
    # The two unequal-propagator scalar boxes give a divided logarithm.
    ck = (const["V_us"]*const["V_cs"])**2 / (128*pi*pi)
    coefficients = {
        "Phi1": ck*y1**4/m1**2*qcd(const, m1),
        "Phi2": ck*y2**4/m2**2*qcd(const, m2),
        "mixed": ck*2*(y1*y2)**2*log(m2**2/m1**2)/(m2**2-m1**2)*qcd(const, sqrt(m1*m2)),
    }
    x_scale = (2/3*const["m_D0"]*const["f_D_GeV"]**2*const["B1_D_3GeV"]
               * const["tau_D0_s"]/hb/(const["x12_central"]+1.96*const["x12_sigma"]))
    combined = sum(coefficients.values())
    yc = sqrt(2) * 1.273 / 246.22
    return {
        "rotations": modes,
        "d_sv": np.linalg.svd(down, compute_uv=False).tolist(),
        "d_widths_GeV": d_widths.tolist(),
        "n_stable_D": sum(bool(w <= 0) for w in d_widths),
        "tau_D_s": float(hb/d_widths[0]),
        "charm": {"eta_Phi2": qcd(const, m2), "C1_components_GeV_m2": coefficients,
                  "x12_ratios": {k: c*x_scale for k, c in coefficients.items()},
                  "x12_total_ratio": combined*x_scale,
                  "C4_bound_comparison": combined/const["C4_bound_GeV_m2"]},
        "max_tau_3sigma_s_at_archived_masses": max(
            hb/(yn*yn*min(row["M_D"]/(16*pi), row["M_Q"]/(32*pi))) for row in rge["grids"]["3"]
        ),
        "spurion": {
            "charm_H_Yukawa_charge": 3-13,
            "mixing_gamma_16pi2": 3*yc*y2,
            "odd_quartic_fermion_box_beta_16pi2": -12*yc**3*y2,
            "yc_EW_illustrative": yc,
        },
    }
