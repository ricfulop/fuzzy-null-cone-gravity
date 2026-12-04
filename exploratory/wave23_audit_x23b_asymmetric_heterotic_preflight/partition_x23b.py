"""X23B one-loop partition function q-expansion and fundamental-domain integral.

Z = |Xi|^-1 sum_{a,b} C[a;b] prod_f (vartheta[a_f;b_f]/eta)^(1/2) / (eta^2 etabar^2),
written as sum a_mn q^m qbar^n (arXiv:2604.07950v2 Eqs. (7.21) and (7.26)).
Per real fermion: NS/b=0 -> q^(-1/48) prod(1+q^(n-1/2)); NS/b=1 -> q^(-1/48)
prod(1-q^(n-1/2)); R/b=0 -> sqrt2 q^(1/24) prod(1+q^n); R/b=1 -> 0.
Everything is exact (Python ints, Fractions) up to the final quadrature.
"""
from fractions import Fraction as Fr
import collections
import mpmath as mp

from ffcore import NL


def _mul(p, q, deg):
    out = [0] * (deg + 1)
    for i, a in enumerate(p):
        if a == 0 or i > deg:
            continue
        for j, b in enumerate(q):
            if i + j > deg:
                break
            if b:
                out[i + j] += a * b
    return out


def _pow(p, k, deg):
    out = [1] + [0] * deg
    base = list(p[:deg + 1]) + [0] * max(0, deg + 1 - len(p))
    while k:
        if k & 1:
            out = _mul(out, base, deg)
        base = _mul(base, base, deg)
        k >>= 1
    return out


def _series(deg):
    """A, B, D, E in x = q^(1/2) to degree deg (exact ints)."""
    A = [1] + [0] * deg
    B = [1] + [0] * deg
    D = [1] + [0] * deg
    E = [1] + [0] * deg
    for n in range(1, deg + 1):
        k = 2 * n - 1
        if k <= deg:
            f = [0] * (deg + 1); f[0] = 1; f[k] = 1
            A = _mul(A, f, deg)
            f = [0] * (deg + 1); f[0] = 1; f[k] = -1
            B = _mul(B, f, deg)
        k = 2 * n
        if k <= deg:
            f = [0] * (deg + 1); f[0] = 1; f[k] = 1
            D = _mul(D, f, deg)
            # (1 - x^k)^-2 = sum (j+1) x^{jk}
            g = [0] * (deg + 1)
            for j in range(0, deg // k + 1):
                g[j * k] = j + 1
            E = _mul(E, g, deg)
    return A, B, D, E


def q_expansion(model, mmax=4):
    """Exact coefficients a[(m, n)] for m, n <= mmax (Fractions as keys)."""
    deg = 2 * mmax + 2
    A, B, D, E = _series(deg)
    X = model.X
    N = model.N
    groups = collections.defaultdict(complex)
    phase = [1, 1j, -1, -1j]
    for a in range(N):
        va = X[a]
        for b in range(N):
            vb = X[b]
            if ((va & vb)).any():
                continue  # some real fermion has [1;1] -> vartheta = 0
            nL10 = int(va[:NL].sum())
            nR10 = int(va[NL:].sum())
            nL01 = int(vb[:NL].sum())
            nR01 = int(vb[NL:].sum())
            nL00 = NL - nL10 - nL01
            nR00 = (len(va) - NL) - nR10 - nR01
            assert (nL10 + nR10) % 2 == 0
            w = phase[int(model.Cexp[a, b])] * (2 ** ((nL10 + nR10) // 2))
            groups[(nL00, nL01, nL10, nR00, nR01, nR10)] += w
    coeff = collections.defaultdict(lambda: Fr(0))
    cache = {}

    def side(n00, n01, n10):
        key = (n00, n01, n10)
        if key not in cache:
            s = _pow(A, n00, deg)
            s = _mul(s, _pow(B, n01, deg), deg)
            s = _mul(s, _pow(D, n10, deg), deg)
            s = _mul(s, E, deg)
            cache[key] = s
        return cache[key]
    for key, w in groups.items():
        if abs(w) < 1e-12:
            continue
        wr = complex(w)
        if abs(wr.imag) > 1e-9 or abs(wr.real - round(wr.real)) > 1e-9:
            raise RuntimeError("non-integer group weight %s" % w)
        wi = int(round(wr.real))
        nL00, nL01, nL10, nR00, nR01, nR10 = key
        EL = Fr(-1, 2) + Fr(nL10, 16)
        ER = Fr(-1) + Fr(nR10, 16)
        Ls = side(nL00, nL01, nL10)
        Rs = side(nR00, nR01, nR10)
        for i, li in enumerate(Ls):
            if li == 0:
                continue
            m = EL + Fr(i, 2)
            if m > mmax:
                break
            for j, rj in enumerate(Rs):
                if rj == 0:
                    continue
                n = ER + Fr(j, 2)
                if n > mmax:
                    break
                coeff[(m, n)] += Fr(wi * li * rj, N)
    out = {}
    for k, v in coeff.items():
        if v != 0:
            if v.denominator != 1:
                raise RuntimeError("non-integer coefficient %s at %s" % (v, k))
            out[k] = int(v)
    return out


def check_level_matching(coeffs):
    bad = {k: v for k, v in coeffs.items() if (k[0] - k[1]).denominator != 1}
    return bad


def physical_tachyons(coeffs):
    return {k: v for k, v in coeffs.items() if k[0] == k[1] and k[0] < 0}


@mp.workdps(40)
def integral_terms(coeffs, mmax_cut=None):
    """Raw Lambda = int_F d^2tau tau2^-3 sum a_mn q^m qbar^n, split by region.

    Strip y >= 1 after the full-width x average (only m = n survive);
    curved cell sqrt(3)/2 <= y <= 1 with |x| >= sqrt(1-y^2), done with
    y = cos(phi), phi in [0, pi/6] (smooth integrand).
    """
    strip = mp.mpf(0)
    curved = mp.mpf(0)
    per = {}
    for (m, n), a in sorted(coeffs.items()):
        if mmax_cut is not None and (m > mmax_cut or n > mmax_cut):
            continue
        k = m - n
        assert k.denominator == 1
        k = int(k)
        s = mp.mpf(0)
        if k == 0:
            if m < 0:
                raise RuntimeError("physical tachyon term a_%s%s = %d" % (m, n, a))
            if m == 0:
                s = mp.mpf(1) / 2
            else:
                s = mp.expint(3, 4 * mp.pi * mp.mpf(m.numerator) / m.denominator)
        mpn = mp.mpf((m + n).numerator) / (m + n).denominator

        def f(phi, k=k, mpn=mpn):
            y = mp.cos(phi)
            sphi = mp.sin(phi)
            if k == 0:
                X = 1 - 2 * sphi
            else:
                X = -mp.sin(2 * mp.pi * k * sphi) / (mp.pi * k)
            return sphi * y ** -3 * mp.e ** (-2 * mp.pi * mpn * y) * X
        c = mp.quad(f, [0, mp.pi / 12, mp.pi / 6])
        strip += a * s
        curved += a * c
        per[(str(m), str(n))] = (a, float(a * s), float(a * c))
    return strip, curved, per


PREFACTOR_2408_03928 = -1 / (2 * (2 * mp.pi) ** 4)   # Eq. (5.1) of arXiv:2408.03928
