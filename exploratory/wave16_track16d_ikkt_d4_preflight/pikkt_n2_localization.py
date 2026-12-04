"""Task 6 (optional): own N = 2 reproduction of polarized-IKKT localization targets.

Source: S. Komatsu, A. Martina, J. Penedones, A. Vuignier, X. Zhao, "Einstein gravity from a matrix
integral - Part II", arXiv:2411.18678v2 (KMPVZ-II).  Printed page numbers (PDF page = printed + 1).
  T1  Eq. (4.2) [p. 19] (direct moduli integral) equals the erfc closed form Eq. (4.3) [p. 19].
  T2  Fig. 2 caption [p. 20]: log Z_SU(2)(Omega) has a minimum at Omega ~ 4.2046(5).
  T3  Eqs. (4.44)-(4.46) [pp. 26-27]: upper-half-plane residues of the trivial-saddle integrand give
      Z^IKKT_trivial = 2^8 * 35 * pi^(31/2), Z^IKKT_irrep = 2^8 * 5^3 * pi^(31/2), sum = 2^13 * 5 * pi^(31/2)
      = Z_IKKT(N = 2) of Eq. (2.4) [p. 6].
  T4  Eq. (4.6) [p. 20]: <Tr phi^2>_SU(2) -> 2 (3 Omega / 16)^2 at large Omega (irreducible saddle).
  T5  small-Omega limit (Eq. (4.29) [p. 24] with the SU(2) trace removed via Eq. (4.4) [p. 19]):
      <Tr phi^2>_SU(2) -> -2^6 / (3 Omega^2).
This is the 16-supercharge D = 10 polarized model, not the D = 4 type-I model of tasks P1-P4: the
reproduction validates our quadrature and transcription, not the D = 4 method.
"""
from __future__ import annotations

import json
import time

import mpmath as mp
import sympy as sp

mp.mp.dps = 40
TWO = mp.mpf(2)


def fx(x):
    return (4 + x ** 2) ** 3 * x ** 2 / ((1 + x ** 2) ** 3 * (9 + x ** 2))


def moment(Om, k=0):
    """int_R dx f(x) x^(2k) exp(-3 Om^4 x^2 / 2^14)."""
    a = 3 * mp.mpf(Om) ** 4 / TWO ** 14
    g = lambda x: fx(x) * x ** (2 * k) * mp.exp(-a * x * x)
    scale = 1 / mp.sqrt(a)
    pts = [0, 1, 3, 10] + [scale * t for t in (0.5, 1, 2, 4, 8)] + [mp.inf]
    pts = sorted(set(pts), key=lambda v: float(v) if v != mp.inf else 1e300)
    return 2 * mp.quad(g, pts)


def Z_eq42(Om):
    Om = mp.mpf(Om)
    triv = TWO ** 16 * mp.pi ** (mp.mpf(29) / 2) / 3 * moment(Om)
    irr = TWO ** 8 * 125 * mp.pi ** (mp.mpf(31) / 2) * mp.exp(27 * Om ** 4 / TWO ** 14)
    return triv + irr, triv, irr


def Z_eq43(Om):
    Om = mp.mpf(Om)
    s3 = mp.sqrt(3)
    pi15 = mp.pi ** 15
    pi312 = mp.pi ** (mp.mpf(31) / 2)
    t = (TWO ** 23 * pi15 / (3 * s3 * Om ** 2) - 5 * 9 * 8 * s3 * pi15 * Om ** 2
         + 27 * s3 * pi15 * Om ** 6 / TWO ** 9
         + pi312 * mp.exp(3 * Om ** 4 / TWO ** 14) * mp.erfc(s3 * Om ** 2 / TWO ** 7)
         * (195 * TWO ** 7 + 81 * Om ** 4 / TWO ** 4 - 81 * Om ** 8 / TWO ** 16)
         + 125 * TWO ** 8 * pi312 * mp.exp(27 * Om ** 4 / TWO ** 14)
         * (1 - mp.erfc(3 * s3 * Om ** 2 / TWO ** 7) / 2))
    return t


def trphi2k(Om, k):
    """Eq. (4.5): <Tr phi^(2k)>_SU(2)."""
    Om = mp.mpf(Om)
    Z = Z_eq42(Om)[0]
    triv = TWO ** 17 * mp.pi ** (mp.mpf(29) / 2) / 3 * (-1 / TWO ** 8) ** k * moment(Om, k)
    irr = 125 * TWO ** 9 * mp.pi ** (mp.mpf(31) / 2) * (mp.mpf(3) / 16) ** (2 * k) * mp.exp(27 * Om ** 4 / TWO ** 14)
    return Om ** (2 * k) * (triv + irr) / Z


def Z_U1(Om):
    """Eq. (3.66): Z = Z_U(1) Z_SU(N)."""
    return TWO ** 14 * mp.pi ** 5 / (3 * mp.sqrt(3) * mp.mpf(Om) ** 2)


def Z_IKKT_exact(N):
    """Eq. (2.4): Z_IKKT = (2 pi)^((10N+11)(N-1)/2) / (sqrt N prod_{k<N} k!) * sum_{m|N} 1/m^2, exact in sympy."""
    pref = (2 * sp.pi) ** sp.Rational((10 * N + 11) * (N - 1), 2) / (sp.sqrt(N) * sp.prod([sp.factorial(k) for k in range(1, N)]))
    return sp.nsimplify(pref * sum(sp.Rational(1, m * m) for m in range(1, N + 1) if N % m == 0))


def residues_trivial():
    x = sp.symbols("x")
    f = (4 + x ** 2) ** 3 * x ** 2 / ((1 + x ** 2) ** 3 * (9 + x ** 2))
    res = sp.residue(f, x, sp.I) + sp.residue(f, x, 3 * sp.I)
    z_triv = sp.simplify(sp.Rational(2 ** 16, 3) * sp.pi ** sp.Rational(29, 2) * 2 * sp.pi * sp.I * res)
    z_irr = 2 ** 8 * 5 ** 3 * sp.pi ** sp.Rational(31, 2)
    return sp.simplify(res), z_triv, z_irr


def argmin_logZ(kind):
    def F(om):
        Z = Z_eq42(om)[0]
        if kind == "U(2)":
            Z = Z * Z_U1(om)
        return mp.log(Z)
    dF = lambda om: mp.diff(F, om)
    root = mp.findroot(dF, mp.mpf(4.2))
    return root, F(root)


def main():
    t0 = time.process_time()
    out = {"source": "arXiv:2411.18678v2 (KMPVZ-II), printed page numbers", "tests": []}
    # T1
    rel = []
    for om in (0.3, 1.0, 2.0, 4.2, 8.0):
        a = Z_eq42(om)[0]
        b = Z_eq43(om)
        rel.append({"omega": om, "Z_eq42": float(a), "Z_eq43": float(b), "rel_diff": float(abs(a - b) / abs(a))})
    out["tests"].append({"id": "T1", "what": "Eq. (4.2) direct quadrature vs Eq. (4.3) erfc closed form, p. 19",
                         "rows": rel, "max_rel_diff": max(r["rel_diff"] for r in rel)})
    # T2
    rs, fs = argmin_logZ("SU(2)")
    ru, fu = argmin_logZ("U(2)")
    out["tests"].append({"id": "T2", "what": "argmin of log Z(Omega), Fig. 2 caption p. 20 quotes 4.2046(5)",
                         "paper_value": 4.2046, "argmin_SU2": float(rs), "logZ_SU2_at_min": float(fs),
                         "argmin_U2": float(ru), "logZ_U2_at_min": float(fu),
                         "rel_dev_SU2": float(abs(rs - 4.2046) / 4.2046),
                         "rel_dev_U2": float(abs(ru - 4.2046) / 4.2046)})
    # T3
    res, z_triv, z_irr = residues_trivial()
    total = sp.simplify(z_triv + z_irr)
    target = Z_IKKT_exact(2)
    out["tests"].append({"id": "T3", "what": "Omega -> 0 residue prescription, Eqs. (4.44)-(4.46) pp. 26-27",
                         "sum_residues": str(res), "Z_trivial": str(z_triv), "Z_irrep": str(z_irr),
                         "sum": str(total), "Z_IKKT_eq_2_4": str(target),
                         "exact_match_trivial": bool(sp.simplify(z_triv - 2 ** 8 * 35 * sp.pi ** sp.Rational(31, 2)) == 0),
                         "exact_match_total": bool(sp.simplify(total - target) == 0)})
    # T4, T5
    om = 8.0
    v = trphi2k(om, 1)
    lim = 2 * (3 * mp.mpf(om) / 16) ** 2
    out["tests"].append({"id": "T4", "what": "<Tr phi^2> -> 2 (3 Omega/16)^2, Eq. (4.6) p. 20", "omega": om,
                         "value": float(v), "limit": float(lim), "rel_dev": float(abs(v - lim) / lim)})
    om = 0.05
    v = trphi2k(om, 1)
    lim = -TWO ** 6 / (3 * mp.mpf(om) ** 2)
    out["tests"].append({"id": "T5", "what": "<Tr phi^2>_SU(2) -> -2^6/(3 Omega^2), Eqs. (4.29), (4.4)", "omega": om,
                         "value": float(v), "limit": float(lim), "rel_dev": float(abs(v - lim) / abs(lim))})
    # sign change of <Tr phi^2> (Fig. 3 p. 20 shows one; the paper quotes no number, so this is ours only)
    root = mp.findroot(lambda o: trphi2k(o, 1), mp.mpf(4.0))
    out["derived_not_in_paper"] = {"omega_zero_of_TrPhi2_SU2": float(root)}
    # targets at N = 3, 4 (exact closed forms only)
    out["Z_IKKT_exact"] = {str(N): str(Z_IKKT_exact(N)) for N in (2, 3, 4)}
    out["cpu_seconds"] = time.process_time() - t0
    within = [out["tests"][0]["max_rel_diff"] < 1e-2, min(out["tests"][1]["rel_dev_SU2"], out["tests"][1]["rel_dev_U2"]) < 1e-2,
              out["tests"][2]["exact_match_total"], out["tests"][3]["rel_dev"] < 1e-2, out["tests"][4]["rel_dev"] < 1e-2]
    out["all_within_1pct"] = bool(all(within))
    return out


if __name__ == "__main__":
    print(json.dumps(main(), indent=1, allow_nan=False))
