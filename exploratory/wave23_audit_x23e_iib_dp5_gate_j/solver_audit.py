"""Independent audit of 23E Task 3: the arXiv:2107.09064v3 Sec. 6.1 control and its integral frame.

Exact (Fractions/sympy): intersection tensor of Eq. (6.5) as printed, PFV data p = N^-1 K, K.p, -M.K,
e^{K0}, flux-shift integrality, and the integral symplectic monodromy T_b of the LCS period vector
under z^b -> z^b + 1 (the cheap validation 23E's pilot would perform on Model I).

Numerical (mpmath, needs the hash-locked arXiv source tar, read as data only): the one-field
effective superpotential along z = p tau with ALL GV rows of the ancillary file, solved for
D_tau W = 0 (and dW = 0), compared with W_0.dat and with 23E's six-F-term solve.
"""
import hashlib
import tarfile
from fractions import Fraction
from itertools import permutations

import mpmath
import sympy as sp

TAR_SHA256 = "03c7d9d76e04f4bb294503043b1ef0d64ef458465ff0af2a0f8e9e0b8862e92b"
TAR_URL = "https://arxiv.org/src/2107.09064"
MEMBER = "anc/paper_data/5-113-4627-{}/{}"

# Eq. (6.5), upper-triangular display kappa_{a'ab}, a' <= a <= b (1-based in the paper).
KAPPA_DISPLAY = {
    (1, 1, 1): 89, (1, 1, 3): 16, (1, 1, 4): 12, (1, 1, 5): 7, (1, 3, 4): 3, (1, 4, 5): 3, (1, 5, 5): -3,
    (2, 2, 2): 8, (2, 2, 3): -2, (2, 2, 4): -2, (2, 2, 5): -2, (2, 3, 4): 1, (2, 4, 5): 1, (5, 5, 5): -1,
}
C2 = (146, -4, 24, 24, 14)
CHI_MIRROR = 2 * (5 - 113)
VACUA = {
    "main": {"M": (0, 2, 4, 11, -8), "K": (8, -15, 11, -2, 13),
             "p_printed": (Fraction(7, 58), Fraction(15, 58), Fraction(101, 116), Fraction(151, 58), Fraction(-13, 116)),
             "half_MK_printed": Fraction(56), "eK0_printed": Fraction(1170672, 12843563),
             "q": ((0, -2, 1, 0, 1), (3, 0, 0, 0, 1)), "gv": (-2, 252), "W0_printed": 6.46e-62, "gs_printed": 0.011},
    "alternative": {"M": (0, 2, 4, 13, -8), "K": (0, -14, 9, -1, 10),
                    "p_printed": (Fraction(9, 70), Fraction(-1, 140), Fraction(141, 280), Fraction(81, 40), Fraction(-73, 280)),
                    "half_MK_printed": Fraction(83, 2), "eK0_printed": Fraction(5488000, 20186543),
                    "q": ((1, 1, 0, 0, 0), (3, 0, 0, 0, 1)), "gv": (-2, 252), "W0_printed": 1.13e-95, "gs_printed": 0.0036},
}
N_MOD = 5


def kappa():
    k = {}
    for (a, b, c), v in KAPPA_DISPLAY.items():
        for perm in set(permutations((a - 1, b - 1, c - 1))):
            k[perm] = v
    return lambda a, b, c: k.get((a, b, c), 0)


KAP = kappa()


def dot(x, y):
    return sum(Fraction(a) * b for a, b in zip(x, y))


def solve(matrix, rhs):
    n = len(rhs)
    m = [[Fraction(v) for v in row] + [Fraction(r)] for row, r in zip(matrix, rhs)]
    for c in range(n):
        p = next(r for r in range(c, n) if m[r][c] != 0)
        m[c], m[p] = m[p], m[c]
        for r in range(n):
            if r != c and m[r][c] != 0:
                f = m[r][c] / m[c][c]
                m[r] = [a - f * b for a, b in zip(m[r], m[c])]
    return tuple(m[i][n] / m[i][i] for i in range(n))


def a_matrix():
    """a_ab = kappa_aab/2 (a >= b), kappa_abb/2 (a < b), as defined below Eq. (2.5)."""
    return [[Fraction(KAP(a, a, b) if a >= b else KAP(a, b, b), 2) for b in range(N_MOD)] for a in range(N_MOD)]


def pfv(name):
    v = VACUA[name]
    M, K = v["M"], v["K"]
    N = [[sum(KAP(a, b, c) * M[c] for c in range(N_MOD)) for b in range(N_MOD)] for a in range(N_MOD)]
    p = solve(N, K)
    kppp = sum(KAP(a, b, c) * p[a] * p[b] * p[c] for a in range(N_MOD) for b in range(N_MOD) for c in range(N_MOD))
    amat = a_matrix()
    aM = [sum(amat[a][b] * M[b] for b in range(N_MOD)) for a in range(N_MOD)]
    actions = [dot(q, p) for q in v["q"]]
    mq = [dot(M, q) for q in v["q"]]
    return {
        "p": [str(x) for x in p], "p_matches_print": p == v["p_printed"],
        "K_dot_p": str(dot(K, p)), "minus_M_dot_K_covering": str(-dot(M, K)),
        "minus_half_M_dot_K": str(-dot(M, K) / 2), "printed_minus_half_M_dot_K": str(v["half_MK_printed"]),
        "printed_charge_matches": -dot(M, K) / 2 == v["half_MK_printed"],
        "mobile_D3_quotient": str(Fraction(60) + dot(M, K) / 2),
        "eK0": str(1 / (Fraction(4, 3) * kppp)), "eK0_matches_print": 1 / (Fraction(4, 3) * kppp) == v["eK0_printed"],
        "c2_M_over_24": str(dot(C2, M) / 24), "aM": [str(x) for x in aM],
        "flux_shift_integral": (dot(C2, M) / 24).denominator == 1 and all(x.denominator == 1 for x in aM),
        "leading_actions": [str(x) for x in actions], "M_dot_q": [str(x) for x in mq],
        "racetrack_coefficients": [str(m_ * g) for m_, g in zip(mq, v["gv"])],
        "rho_action_per_covering_unit": float(min(actions) / -dot(M, K)),
    }


def monodromy():
    """T_b with Pi(z + e_b) = T_b Pi(z), Pi = (F_0, F_a, 1, z^a), F = F_poly of Eq. (2.5)."""
    z = sp.symbols("z1:6")
    const = sp.Symbol("c0")                         # zeta(3) chi / (2 (2 pi i)^3): kept symbolic
    amat = a_matrix()
    F = (-sp.Rational(1, 6) * sum(KAP(a, b, c) * z[a] * z[b] * z[c] for a in range(5) for b in range(5) for c in range(5))
         + sp.Rational(1, 2) * sum(sp.Rational(amat[a][b].numerator, amat[a][b].denominator) * z[a] * z[b]
                                   for a in range(5) for b in range(5))
         + sum(sp.Rational(C2[a], 24) * z[a] for a in range(5)) + const)
    Fa = [sp.diff(F, v) for v in z]
    F0 = sp.expand(2 * F - sum(v * f for v, f in zip(z, Fa)))
    pi_vec = [F0, *Fa, sp.Integer(1), *z]
    n = len(pi_vec)
    sigma = sp.zeros(n, n)
    for i in range(n // 2):
        sigma[i, n // 2 + i] = 1
        sigma[n // 2 + i, i] = -1
    results = []
    for b in range(5):
        shifted = [sp.expand(e.subs({z[b]: z[b] + 1}, simultaneous=True)) for e in pi_vec]
        T = sp.zeros(n, n)
        for i, target in enumerate(shifted):
            # Solve exactly: target = sum_j T_ij Pi_j as a polynomial identity in z and c0.
            unknowns = sp.symbols(f"u0:{n}")
            ansatz = sp.expand(sum(u * e for u, e in zip(unknowns, pi_vec)))
            eqs = sp.Poly(sp.expand(ansatz - target), *z, const).coeffs()
            sol = sp.solve(eqs, unknowns, dict=True)
            assert len(sol) == 1
            for j, u in enumerate(unknowns):
                T[i, j] = sol[0].get(u, 0)
        integral = all(sp.nsimplify(x).is_integer for x in T)
        symplectic = sp.simplify(T.T * sigma * T - sigma) == sp.zeros(n, n)
        results.append({"b": b + 1, "integral": bool(integral), "symplectic": bool(symplectic),
                        "max_abs_entry": int(max(abs(x) for x in T)) if integral else None})
    return results


def sha256_of(path):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_member(tar, name):
    with tar.extractfile(name) as handle:
        return handle.read().decode("ascii")


def numeric_control(archive, which="main"):
    """Solve the one-field PFV problem with all ancillary GV rows (data read, never executed)."""
    assert sha256_of(archive) == TAR_SHA256, "archive hash mismatch"
    with tarfile.open(archive) as tar:
        M = tuple(int(x) for x in read_member(tar, MEMBER.format(which, "M_vec.dat")).strip().split(","))
        K = tuple(int(x) for x in read_member(tar, MEMBER.format(which, "K_vec.dat")).strip().split(","))
        curves = [tuple(int(x) for x in line.split(",")) for line in
                  read_member(tar, MEMBER.format(which, "dual_curves.dat")).split()]
        gvs = [int(x) for x in read_member(tar, MEMBER.format(which, "dual_curves_gv.dat")).strip().split(",")]
        points = [tuple(int(x) for x in line.split(",")) for line in
                  read_member(tar, MEMBER.format(which, "dual_points.dat")).split()]
        w0_file = float(read_member(tar, MEMBER.format(which, "W_0.dat")))
        gs_file = float(read_member(tar, MEMBER.format(which, "g_s.dat")))
    v = VACUA[which]
    assert (M, K) == (v["M"], v["K"]) and len(curves) == len(gvs)
    # Basis check: GLSM relations sum_i q_i (1, v_i) = 0 hold; D6..D9 integral in D1..D5 iff det = +-1.
    relations_ok = all(sum(c[i + 1] * points[i + 1][k] for i in range(9)) == 0 for c in curves for k in range(4)) \
        and all(sum(c) == 0 for c in curves)
    det69 = sp.Matrix([points[i] for i in range(6, 10)]).det()
    p = tuple(Fraction(x) for x in pfv(which)["p"])
    rows = []
    for c, g in zip(curves, gvs):
        q = c[1:6]
        mq, act = dot(M, q), dot(q, p)
        rows.append((q, g, mq, act))
    positive_on_listed = all(r[3] > 0 for r in rows)
    active = sorted((r for r in rows if r[1] != 0 and r[2] != 0), key=lambda r: r[3])
    zeta = 1 / (mpmath.mpf(2) ** 1.5 * mpmath.pi ** 2.5)
    mpmath.mp.dps = 60

    def w_eff(tau, subset):
        return -zeta * sum(int(r[2]) * r[1] * mpmath.polylog(2, mpmath.exp(2j * mpmath.pi * tau * mpmath.mpf(r[3].numerator) / r[3].denominator))
                           for r in subset)

    def dw(tau, subset):
        return -zeta * sum(int(r[2]) * r[1] * (2j * mpmath.pi * mpmath.mpf(r[3].numerator) / r[3].denominator)
                           * -mpmath.log(1 - mpmath.exp(2j * mpmath.pi * tau * mpmath.mpf(r[3].numerator) / r[3].denominator))
                           for r in subset)

    out = {"members_read": ["M_vec.dat", "K_vec.dat", "dual_curves.dat", "dual_curves_gv.dat", "dual_points.dat",
                            "W_0.dat", "g_s.dat"],
           "gv_rows": len(rows), "glsm_relations_hold": relations_ok, "det_v6_to_v9": int(det69),
           "p_positive_on_all_listed_curves": positive_on_listed,
           "two_smallest_active_actions": [str(r[3]) for r in active[:2]],
           "two_smallest_active_curves": [list(r[0]) for r in active[:2]],
           "W0_file": w0_file, "gs_file_KKLT": gs_file}
    lead = active[:2]
    for label, subset in (("two_term", lead), ("all_rows", active)):
        for kahler in (False, True):
            def eq(s):
                tau = 1j * s
                d = dw(tau, subset)
                if kahler:                       # K_eff = -4 log Im(tau): K_tau = 2 i / Im(tau)
                    d += 2j / s * w_eff(tau, subset)
                return mpmath.im(d)              # W real and dW, K_tau W imaginary on tau = i s
            s0 = mpmath.findroot(eq, mpmath.mpf(1) / 0.0111)
            w0 = abs(w_eff(1j * s0, subset))
            out[f"{label}_{'DtauW' if kahler else 'dW'}"] = {
                "gs": float(1 / s0), "abs_W0": float(w0), "rel_dev_W0_file": float(w0 / w0_file - 1)}
    return out


def audit(archive=None):
    out = {"vacua": {k: pfv(k) for k in VACUA}, "monodromy": monodromy(), "chi_mirror": CHI_MIRROR,
           "source": {"url": TAR_URL, "sha256": TAR_SHA256}}
    if archive is not None:
        out["numeric_main"] = numeric_control(archive, "main")
    return out


if __name__ == "__main__":
    import json
    import sys
    print(json.dumps(audit(sys.argv[1] if len(sys.argv) > 1 else None), indent=1, allow_nan=False)[:5000])
