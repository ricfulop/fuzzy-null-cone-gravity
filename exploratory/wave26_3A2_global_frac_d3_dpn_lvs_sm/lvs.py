"""Conditional, reduced LVS Hessian for the smooth-family topological data."""
import mpmath as mp


def reduced_diagnostic():
    """Full BBHL F-term with fixed S,U and the leading D7 soft uplift.

    Coordinates are log(V), tau3, tau4, rho_b, rho3, rho4. Potentials and
    eigenvalues use the common unit exp(K_S+K_cs)*abs(W0)^2 at each point.
    """
    with mp.workdps(55):
        d = 1 / (3 * mp.sqrt(2))
        a = 2 * mp.pi
        gs = mp.mpf("0.01")
        xi = 96 * mp.zeta(3) / (2 * (2 * mp.pi)**3)
        zeta = xi / gs**mp.mpf("1.5")
        # Eqs. (5.14), (5.29), with n_b=1 and charge 2.
        uplift = 1 / (2 * mp.sqrt(2) * mp.pi * d**(mp.mpf(1) / 3))
        power = mp.mpf(3) / 2

        def geometric_data(log_v, tau3, tau4):
            volume = mp.exp(log_v)
            taus = [(volume/d + tau3**power + tau4**power)**(1/power), tau3, tau4]
            signs = (1, -1, -1)
            vi = [power*d*s*mp.sqrt(t) for s, t in zip(signs, taus)]
            vii = [v/(2*t) for v, t in zip(vi, taus)]
            corrected_v = volume + zeta/2
            ki = mp.matrix([-v/corrected_v for v in vi])
            metric = (vi_outer(vi) / corrected_v**2 -
                      mp.diag(vii) / corrected_v) / 2
            return volume, taus, vi, corrected_v, ki, metric

        def potential(q, log_ratio):
            log_v, tau3, tau4, _, rho3, rho4 = q
            volume, _, _, corrected_v, ki, metric = geometric_data(log_v, tau3, tau4)
            terms = [mp.exp(-a * (t + 1j*r) - log_ratio)
                     for t, r in ((tau3, rho3), (tau4, rho4))]
            w = 1 + sum(terms)
            dw = mp.matrix([0, *(-a*t for t in terms)]) + ki*w
            return mp.re(((dw.H * mp.lu_solve(metric, dw))[0] - 3*abs(w)**2)
                         / corrected_v**2) + uplift / volume**(mp.mpf(8)/3)

        def symmetric(log_v, tau_s, log_ratio):
            return potential((log_v, tau_s, tau_s, 0, mp.mpf("0.5"), mp.mpf("0.5")),
                             log_ratio)

        def stationary(log_v, tau_s, log_ratio):
            scale = mp.exp(3*log_v)
            return (scale*mp.diff(lambda v: symmetric(v, tau_s, log_ratio), log_v),
                    scale*mp.diff(lambda t: symmetric(log_v, t, log_ratio), tau_s))

        mink = mp.findroot(
            lambda v, t, w: (*stationary(v, t, w), mp.exp(3*v)*symmetric(v, t, w)),
            (mp.log(5364), mp.mpf("39.82"), mp.log(mp.mpf("6.85e-105"))),
            tol=mp.mpf("1e-46")
        )
        results = {}
        for label, shift in (("minkowski", 0), ("positive_energy", mp.log(mp.mpf("1.01")))):
            log_ratio = mink[2] + shift
            log_v, tau_s = mp.findroot(lambda v, t: stationary(v, t, log_ratio),
                                       (mink[0], mink[1]), tol=mp.mpf("1e-46"))
            q = (log_v, tau_s, tau_s, mp.mpf(0), mp.mpf("0.5"), mp.mpf("0.5"))
            volume, taus, vi, _, _, metric = geometric_data(*q[:3])
            jac = mp.eye(3)
            jac[0, 0] = volume / vi[0]
            jac[0, 1], jac[0, 2] = -vi[1]/vi[0], -vi[2]/vi[0]
            g = mp.zeros(6)
            g[:3, :3] = 2 * jac.T * metric * jac
            g[3:, 3:] = 2 * metric
            hessian = mp.matrix(6)
            gradient = []
            for i in range(6):
                orders = [int(k == i) for k in range(6)]
                gradient.append(mp.diff(lambda *x: potential(x, log_ratio), q, orders))
                for j in range(i, 6):
                    orders = [int(k == i) + int(k == j) for k in range(6)]
                    hessian[i, j] = mp.diff(lambda *x: potential(x, log_ratio), q, orders)
                    hessian[j, i] = hessian[i, j]
            assert all(hessian[3, i] == 0 for i in range(6))
            # Remove the exact shift row before solving the nonzero block.
            # The induced axion metric on the quotient is its Schur complement.
            indices = [0, 1, 2, 4, 5]
            reduced_h = mp.matrix([[hessian[i, j] for j in indices] for i in indices])
            reduced_g = mp.matrix([
                [g[i, j] - g[i, 3]*g[3, j]/g[3, 3] for j in indices] for i in indices
            ])
            linv = mp.cholesky(reduced_g)**-1
            eig = mp.eigsy(linv * reduced_h * linv.T, eigvals_only=True)
            assert min(eig) > 0
            tb, t3, t4 = mp.sqrt(taus[0]/2), -mp.sqrt(tau_s/2), -mp.sqrt(tau_s/2)
            results[label] = {
                "g_s_input": format_mpf(gs),
                "volume": format_mpf(volume),
                "tau_b": format_mpf(taus[0]),
                "tau_3_and_4": format_mpf(tau_s),
                "ratio_W0_to_As": mp.nstr(mp.exp(log_ratio), 12),
                "scaled_potential": format_mpf(potential(q, log_ratio)*volume**3),
                "scaled_gradient_max": mp.nstr(max(map(abs, gradient))*volume**3, 6),
                "reduced_mass_squared_eigenvalues": ["0", *map(format_mpf, eig)],
                "nonshrinking_mori_generator_pairings": list(
                    map(format_mpf, (-t3, -t4, tb+t3, tb+t4, tb+t3+t4))
                ),
            }
        return results


def vi_outer(vi):
    column = mp.matrix(vi)
    return column * column.T


def format_mpf(value):
    # Suppress arithmetic noise well below the specified solver tolerance.
    return mp.nstr(value, 12) if abs(value) >= mp.mpf("1e-40") else "0"
