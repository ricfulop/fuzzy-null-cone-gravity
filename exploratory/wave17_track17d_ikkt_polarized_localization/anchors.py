"""Independent high-precision SU(2) controls for Eqs. (4.2)–(4.6), (4.29)."""
from time import process_time

import mpmath as mp

from localization import base, coefficient, sector


def measure(omega, moment=0):
    alpha = 3 * omega**4 / 2**14
    width = 1/mp.sqrt(alpha)
    def integrand(x):
        x2 = x*x
        loop = (4+x2)**3*x2 / ((1+x2)**3*(9+x2))
        return loop * x2**moment * mp.exp(-alpha * x2)

    breaks = sorted({mp.mpf(0), mp.mpf(1), mp.mpf(3), mp.mpf(10),
                     *(width*t for t in (mp.mpf("0.5"), 1, 2, 4, 8)), mp.inf})
    return 2 * mp.quad(integrand, breaks)


def irrep(omega):
    return (2**8*125 * mp.pi**(mp.mpf(31)/2)) * mp.exp(27*omega**4/2**14)


def direct(omega, want_moment=False):
    prefactor = 2**16 * mp.pi**(mp.mpf(29)/2)/3
    irreducible = irrep(omega)
    total = prefactor*measure(omega) + irreducible
    if not want_moment:
        return total
    return omega**2 * (irreducible*mp.mpf(9)/128 - prefactor*measure(omega, 1)/128)/total


def erfc_form(omega):
    # Eq. (4.3), grouped using alpha as in Eq. (4.2).
    alpha = 3 * omega**4 / 2**14
    root = mp.sqrt(alpha)
    integral = (
        mp.sqrt(mp.pi) * (1/root - mp.mpf(135)*root/64 + 27*root**3/16)
        + mp.pi * mp.exp(alpha) * mp.erfc(root) *
        (mp.mpf(585)/512 + mp.mpf(81)*alpha/64 - mp.mpf(27)*alpha**2/16)
        - mp.pi * mp.mpf(375)/512 * mp.exp(9*alpha)*mp.erfc(3*root)
    )
    return irrep(omega) + 2**16 * mp.pi**(mp.mpf(29)/2)/3 * integral


def error(value, target):
    return float(abs(value-target)/abs(target))


def run(residue_n2):
    start = process_time()
    with mp.workdps(45):
        t1 = []
        for value in ("0.3", "1", "2", "4.2", "8"):
            omega = mp.mpf(value)
            closed = erfc_form(omega)
            # The general implementation is also checked against the independent closed form.
            g = sum(sector(p, float(omega), start+90)["methods"]["gauss"]["Z"]
                    for p in ((1, 1), (2,)))
            t1.append(dict(omega=float(omega), direct=float(direct(omega)), closed=float(closed),
                           relative_error=error(direct(omega), closed),
                           general_gauss_relative_error=error(g, closed)))
        exact_root = mp.findroot(lambda o: mp.diff(erfc_form, o), (mp.mpf(4), mp.mpf("4.5")))
        direct_root = mp.findroot(lambda o: direct(o, True), (mp.mpf(4), mp.mpf("4.5")))
        # Earlier CPU controls used finite endpoints. Check those and also use masses
        # deep enough in the asymptotic regimes for the new 1e-8 requirement.
        large = lambda o: 2*(3*o/16)**2
        small = lambda o: -mp.mpf(64)/(3*o**2)
        endpoints = []
        for key, fn, old_mass, old_result, mass in (
            ("T4", large, "8", "4.497518611637232", "11"),
            ("T5", small, "0.05", "-8532.374072374723", "0.0002"),
        ):
            old = direct(mp.mpf(old_mass), True)
            value = direct(mp.mpf(mass), True)
            endpoints.append(dict(id=key, previous_omega=float(old_mass), previous_value=float(old),
                                  previous_replay_relative_error=error(old, mp.mpf(old_result)),
                                  previous_limit_relative_gap=error(old, fn(mp.mpf(old_mass))),
                                  asymptotic_omega=float(mass), asymptotic_value=float(value),
                                  asymptotic_limit=float(fn(mp.mpf(mass))),
                                  asymptotic_relative_error=error(value, fn(mp.mpf(mass)))))
        irrep_rows = []
        for n, rational in ((2, mp.mpf(125)/128), (3, mp.mpf(1000)/1029), (4, mp.mpf(1331)/1372)):
            for mass in (2.0, 4.2, 8.0):
                om = mp.mpf(mass)
                expected = rational*mp.exp(9*om**4*(n**3-n)/2**15)
                actual = base(n)*coefficient((n,), mass)
                irrep_rows.append(dict(N=n, omega=mass, Z=actual, expected_Z=float(base(n)*expected),
                                       relative_error=error(actual, base(n)*expected)))
        root_replay = error(direct_root, mp.mpf("4.204650425067124"))
        root_check = error(exact_root, direct_root)
        paper_approx = mp.mpf("4.2046")
        # 4.2046(5) as printed does not support 1e-8 against its central decimal.
        rounded_consistent = abs(direct_root-paper_approx) <= mp.mpf("0.0005")
        t3_pass = (residue_n2["total_over_base"] == "5/4" and
                   [r["Z_over_base"] for r in residue_n2["sectors"]] == ["35/128", "125/128"])
        residuals = [max(r["relative_error"], r["general_gauss_relative_error"]) for r in t1]
        residuals += [root_replay, root_check] + [r["relative_error"] for r in irrep_rows]
        residuals += [r[key] for r in endpoints for key in
                      ("previous_replay_relative_error", "asymptotic_relative_error")]
        return dict(T1=t1, T2=dict(omega_direct=float(direct_root), omega_erfc=float(exact_root),
                                  relative_error=root_check, previous_replay_relative_error=root_replay,
                                  paper_central=float(paper_approx),
                                  paper_central_relative_gap=error(direct_root, paper_approx),
                                  paper_precision_consistent=bool(rounded_consistent)),
                    T3=dict(exact_equal=t3_pass), T4=endpoints[0], T5=endpoints[1],
                    irrep=irrep_rows, max_relative_error=max(residuals),
                    passed=t3_pass and bool(rounded_consistent) and max(residuals) <= 1e-8,
                    cpu_seconds=process_time()-start)
