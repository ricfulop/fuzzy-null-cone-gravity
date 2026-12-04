"""Independent Brown-York tensor at the frozen Kerr cylinder (Probe 3, V2).

Kerr in Boyer-Lindquist coordinates, M = 1. The wall is r = r_w with
r_w - r_+ = (r_+ - r_-) e^2 / (4 r_+^2), e = l_P/M (source-frame mass), i.e.
equatorial proper distance l_P to leading order. With n = sqrt(Delta/Sigma) d_r
the second fundamental form is A_ab = (1/2) n^r d_r g_ab for a, b in {t, theta, phi}
(g_ra = 0 for a != r). The unreferenced Brown-York form is Pi = H gamma - A,
H = gamma^ab A_ab (An-Anderson eq. 1.4). Everything is evaluated in a ZAMO frame
of the induced metric with 120-digit arithmetic.
"""

import mpmath as mp
import sympy as sp

mp.mp.dps = 120
MSUN_LENGTH = mp.mpf("1476.625")      # G M_sun / c^2 in metres (IAU nominal)
PLANCK_LENGTH = mp.mpf("1.616255e-35")  # CODATA 2018

_r, _a, _c = sp.symbols("r a c", positive=True)


def _frame_components():
    s2 = 1 - _c**2
    Sigma = _r**2 + _a**2 * _c**2
    Delta = _r**2 - 2*_r + _a**2
    Acal = (_r**2 + _a**2)**2 - _a**2 * Delta * s2
    gtt = -(1 - 2*_r/Sigma)
    gtp_over_s2 = -2*_a*_r/Sigma
    gpp_over_s2 = Acal/Sigma
    gthth = Sigma
    nr = sp.sqrt(Delta/Sigma)
    # A_ab = (1/2) n^r d_r g_ab ; the sin^2 factors of t-phi and phi-phi are kept outside.
    Att = nr/2*sp.diff(gtt, _r)
    Atp = nr/2*sp.diff(gtp_over_s2, _r)          # times s2
    App = nr/2*sp.diff(gpp_over_s2, _r)          # times s2
    Athth = nr/2*sp.diff(gthth, _r)
    w = -gtp_over_s2/gpp_over_s2                 # frame-dragging angular velocity 2ar/Acal
    alpha2 = -(gtt - gtp_over_s2**2*s2/gpp_over_s2)  # lapse^2 = Delta Sigma / Acal
    # ZAMO frame e0 = (d_t + w d_phi)/alpha, e1 = d_theta/sqrt(g_thth), e2 = d_phi/sqrt(g_pp).
    A00 = (Att + 2*w*Atp*s2 + w**2*App*s2)/alpha2
    A02 = (Atp + w*App)*sp.sqrt(s2)/(sp.sqrt(alpha2)*sp.sqrt(gpp_over_s2))
    A11 = Athth/gthth
    A22 = App/gpp_over_s2
    names = ("A00", "A02", "A11", "A22", "alpha2", "w", "Delta", "Sigma")
    exprs = (A00, A02, A11, A22, alpha2, w, Delta, Sigma)
    return {n: sp.lambdify((_r, _a, _c), e, modules="mpmath") for n, e in zip(names, exprs)}


FRAME = _frame_components()


@mp.workdps(120)
def wall_radius(spin, mass_source):
    a = mp.mpf(spin)
    e = PLANCK_LENGTH / (MSUN_LENGTH * mp.mpf(mass_source))
    rp = 1 + mp.sqrt(1 - a*a)
    rm = 1 - mp.sqrt(1 - a*a)
    return rp + (rp - rm)*e*e/(4*rp*rp), rp, rm, e


@mp.workdps(120)
def proper_distance(spin, mass_source):
    """Equatorial proper radial distance from r_+ to r_w (exact quadrature)."""
    rw, rp, rm, e = wall_radius(spin, mass_source)
    a = mp.mpf(spin)
    # dr = 2 u du with r = r_+ + u^2 removes the inverse-square-root endpoint.
    f = lambda u: 2*(rp + u*u)/mp.sqrt(rp + u*u - rm)  # noqa: E731
    u_w = mp.sqrt(rw - rp)
    return mp.quad(f, [0, u_w]), e, a


@mp.workdps(120)
def pi_at(spin, mass_source, x):
    """Brown-York data at cos^2(theta) = x on the frozen cylinder."""
    rw, rp, rm, e = wall_radius(spin, mass_source)
    a = mp.mpf(spin)
    c = mp.sqrt(mp.mpf(x))
    F = {k: f(rw, a, c) for k, f in FRAME.items()}
    A00, A02, A11, A22 = F["A00"], F["A02"], F["A11"], F["A22"]
    H = -A00 + A11 + A22
    # Pi_hat = H eta - A_hat, eta = diag(-1, 1, 1).
    P = mp.matrix([[-H - A00, 0, -A02], [0, H - A11, 0], [-A02, 0, H - A22]])
    eig_form = sorted(mp.eigsy(P)[0])
    eta = mp.diag([-1, 1, 1])
    mixed = eta * P                      # Pi^a_b in the frame
    ev = sorted(mp.re(z) for z in mp.eig(mixed)[0])
    imag = max(abs(mp.im(z)) for z in mp.eig(mixed)[0])
    # Timelike eigenvector of the mixed tensor: the one with the smallest eigenvalue.
    vals, vecs = mp.eig(mixed)
    k = min(range(3), key=lambda i: mp.re(vals[i]))
    v = [vecs[i, k] for i in range(3)]
    gamma_vv = -abs(v[0])**2 + abs(v[1])**2 + abs(v[2])**2
    pi_vv = sum(mp.conj(v[i])*P[i, j]*v[j] for i in range(3) for j in range(3))
    s = A11 + A22
    b = -A00
    return {
        "x": float(x),
        "negative_form_eigs": sum(1 for z in eig_form if z < 0),
        "positive_form_eigs": sum(1 for z in eig_form if z > 0),
        "form_eigs": [float(z) for z in eig_form],
        "mixed_eigs": [float(z) for z in ev],
        "mixed_imag_max": float(imag),
        "ratio_mixed": float(ev[0]/ev[-1]),
        "ratio_form": float(-eig_form[0]/eig_form[-1]),
        "ratio_over_e2": float(ev[0]/ev[-1]/(e*e)),
        "common_timelike": bool(gamma_vv < 0 and mp.re(pi_vv) < 0),
        "acceleration_b": float(b), "angular_s": float(s), "dragging_v": float(A02),
        "v2_over_b2_relative": float((A02**2/b**2)/(s/b + A02**2/b**2)),
        "lapse": float(mp.sqrt(F["alpha2"])),
    }


def draws(pre19):
    ev = pre19["events"]
    g = ev["GW250114_082203"]
    q = {"lo": 0, "median": 1, "hi": 2}
    out = {"GW250114_082203/median": (g["final_spin"][1], g["final_mass_source"][1])}
    for s in ("lo", "hi"):
        for m in ("lo", "hi"):
            out[f"GW250114_082203/spin_{s}_mass_{m}"] = (g["final_spin"][q[s]], g["final_mass_source"][q[m]])
    out["GW150914/median"] = (ev["GW150914"]["a"], ev["GW150914"]["M_source"])
    out["GW190519_153544/median"] = (ev["GW190519_153544"]["a"], ev["GW190519_153544"]["M_source"])
    return out


@mp.workdps(120)
def run(grid=101):
    from common import F19E, F20E, RES_20E, T19E, pinned_json
    pre19 = pinned_json(T19E, F19E + "prereg_19e.json")
    theirs = {d["key"]: d for d in pinned_json(RES_20E, F20E + "geometry.json")}
    xs = [mp.mpf(k)/(grid - 1) for k in range(grid - 1)] + [1 - mp.mpf(10)**-30]
    result = {}
    for key, (spin, mass) in draws(pre19).items():
        pts = [pi_at(spin, mass, x) for x in xs]
        dist, e, _ = proper_distance(spin, mass)
        ref = theirs[key]
        their_ratio = [p["ratio"] for p in ref["points"]]
        mine = [p["ratio_mixed"] for p in pts]
        # Mass scaling: the ratio divided by e^2 must be mass independent.
        scaled = pi_at(spin, mass * 1000, xs[0])
        result[key] = {
            "spin": spin, "mass_source": mass,
            "e": float(e), "proper_distance_over_e_minus_1": float(dist/e - 1),
            "points": len(pts),
            "lorentzian_every_latitude": all(p["negative_form_eigs"] == 1 and p["positive_form_eigs"] == 2
                                             for p in pts),
            "common_timelike_every_latitude": all(p["common_timelike"] for p in pts),
            "mixed_eigs_real": max(p["mixed_imag_max"] for p in pts) == 0.0,
            "ratio_min": min(mine), "ratio_max": max(mine),
            "ratio_form_min": min(p["ratio_form"] for p in pts),
            "ratio_over_e2_range": [min(p["ratio_over_e2"] for p in pts),
                                    max(p["ratio_over_e2"] for p in pts)],
            "ratio_over_e2_mass_x1000_equator": scaled["ratio_over_e2"],
            "ratio_over_e2_equator": pts[0]["ratio_over_e2"],
            "max_dragging_share_of_ratio": max(p["v2_over_b2_relative"] for p in pts),
            "equator": pts[0], "near_axis": pts[-1],
            "max_rel_diff_vs_20E_ratio": max(abs(m - t)/t for m, t in zip(mine, their_ratio)),
        }
    return result


if __name__ == "__main__":
    import json
    print(json.dumps(run(), indent=1))
