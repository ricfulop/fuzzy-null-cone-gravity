"""Audit X19E probe 3: independent s=-2 Kerr scattering by the MST series (mpmath).

Written for Audit X19E from the Mano-Suzuki-Takasugi formalism as reviewed in
Sasaki & Tagoshi, Living Rev. Relativ. 6 (2003) 6, Sec. 4 (gr-qc/0306120). No code was
read or imported from 19E's kerr_exterior.py, 17E, X16E, 16E or any quarantined commit
(erratum 7). Units G = c = M = 1, time dependence exp(-i omega t + i m phi).

Two independent routes to the energy amplification Z = |R|^2 - 1 are computed:
  Z_inf  from the reflected/incident amplitudes at infinity and the Teukolsky-Starobinsky
         constant (needs |C|^2);
  Z_hor  from the transmitted/incident amplitudes (no |C|^2), i.e. minus the horizon
         absorption fraction.
Their agreement is the flux-conservation check, and Z_inf must vanish at k = 0.
The angular eigenvalue comes from the auditor's own spin-weighted spectral matrix at
working precision.
"""

import mpmath as mp

S = -2


def set_precision(dps=40):
    mp.mp.dps = dps


def _cos_elements(l, lp, m, s):
    """<s l' m| cos theta |s l m> for spin-weighted spherical harmonics."""
    if lp == l:
        return mp.mpf(-m * s) / (l * (l + 1)) if l > 0 else mp.mpf(0)
    if lp == l + 1:
        j = l + 1
        return mp.sqrt(mp.mpf((j * j - m * m) * (j * j - s * s))) / (j * mp.sqrt(mp.mpf(4 * j * j - 1)))
    if lp == l - 1:
        return _cos_elements(lp, l, m, s)
    return mp.mpf(0)


def spheroidal_lambda(ell, m, c, s=S, size=30):
    """Teukolsky lambda = A + c^2 - 2 m c for real c = a omega, mode ell.

    A is the eigenvalue of diag((l-s)(l+s+1)) - c^2 <cos^2> + 2 c s <cos> on
    l = max(|s|,|m|) ... ; cos^2 is built from an enlarged basis so the block is exact.
    """
    lmin = max(abs(s), abs(m))
    big = size + 2
    ls = list(range(lmin, lmin + big))
    C1 = mp.matrix(big, big)
    for i, l in enumerate(ls):
        for jdx, lp in enumerate(ls):
            if abs(l - lp) <= 1:
                C1[jdx, i] = _cos_elements(l, lp, m, s)
    C2 = C1 * C1
    A = mp.matrix(size, size)
    for i in range(size):
        l = ls[i]
        for jdx in range(size):
            A[i, jdx] = -c * c * C2[i, jdx] + 2 * c * s * C1[i, jdx]
        A[i, i] += (l - s) * (l + s + 1)
    ev = mp.eigsy(A, eigvals_only=True)
    ev = sorted([ev[i] for i in range(size)])
    eig = ev[ell - lmin]
    return eig + c * c - 2 * m * c


class MST:
    def __init__(self, a, omega, ell, m, s=S, nmax=60, lam=None):
        self.a = mp.mpf(a)
        self.omega = mp.mpf(omega)
        self.ell, self.m, self.s = ell, m, s
        self.nmax = nmax
        self.eps = 2 * self.omega
        self.kap = mp.sqrt(1 - self.a ** 2)
        self.tau = (self.eps - m * self.a) / self.kap
        self.eps_p = (self.eps + self.tau) / 2
        self.lam = spheroidal_lambda(ell, m, self.a * self.omega, s) if lam is None else lam

    # three-term recurrence
    def alpha(self, nu, n):
        e, k, t, s = self.eps, self.kap, self.tau, self.s
        x = n + nu
        return 1j * e * k * (x + 1 + s + 1j * e) * (x + 1 + s - 1j * e) * (x + 1 + 1j * t) / ((x + 1) * (2 * x + 3))

    def beta(self, nu, n):
        e, s, q, m = self.eps, self.s, self.a, self.m
        x = n + nu
        return (-self.lam - s * (s + 1) + x * (x + 1) + e * e + e * (e - m * q)
                + e * (e - m * q) * (s * s + e * e) / (x * (x + 1)))

    def gamma(self, nu, n):
        e, k, t, s = self.eps, self.kap, self.tau, self.s
        x = n + nu
        return -1j * e * k * (x - s + 1j * e) * (x - s - 1j * e) * (x - 1j * t) / (x * (2 * x - 1))

    def R(self, nu, n):
        r = mp.mpc(0)
        for j in range(self.nmax + 25, n - 1, -1):
            r = -self.gamma(nu, j) / (self.beta(nu, j) + self.alpha(nu, j) * r)
        return r

    def L(self, nu, n):
        l = mp.mpc(0)
        for j in range(-self.nmax - 25, n + 1):
            l = -self.alpha(nu, j) / (self.beta(nu, j) + self.gamma(nu, j) * l)
        return l

    def characteristic(self, nu, n0=0):
        return (self.beta(nu, n0) + self.alpha(nu, n0) * self.R(nu, n0 + 1)
                + self.gamma(nu, n0) * self.L(nu, n0 - 1))

    def solve_nu(self, guess=None):
        """Renormalized angular momentum. Real roots are bracketed on a grid in
        (ell-1, ell) that avoids integers and half-integers (where the recurrence has
        removable poles); sign changes across poles are rejected by the residual test.
        If no real root exists a complex root is sought near ell-1/2 + i y and ell + i y."""
        tol = mp.mpf(10) ** (-mp.mp.dps + 8)
        if guess is not None:
            nu = mp.findroot(self.characteristic, mp.mpc(guess), tol=tol, maxsteps=200)
            self.nu = nu
            return nu
        grid = [mp.mpf(self.ell) - 2 + mp.mpf(i) / 160 for i in range(1, 320)]
        grid = [x for x in grid if abs(2 * x - mp.nint(2 * x)) > mp.mpf("0.01")]
        vals = [self.characteristic(x).real for x in grid]
        found = []
        for (x0, f0), (x1, f1) in zip(zip(grid, vals), zip(grid[1:], vals[1:])):
            if f0 * f1 < 0 and max(abs(f0), abs(f1)) < 5:
                try:
                    root = mp.findroot(lambda x: self.characteristic(x).real, (x0, x1),
                                       solver="anderson", tol=tol, maxsteps=400)
                except (ValueError, ZeroDivisionError):
                    continue
                try:
                    root = mp.findroot(self.characteristic, mp.mpc(root), tol=tol, maxsteps=60)
                except (ValueError, ZeroDivisionError):
                    pass
                if abs(2 * root - mp.nint(2 * root.real)) < mp.mpf("1e-8"):
                    continue  # removable pole of the recurrence, not a root
                try:
                    ok = abs(self.characteristic(root)) < mp.mpf(10) ** (-mp.mp.dps // 2)
                except ZeroDivisionError:
                    ok = False
                if ok:
                    found.append(root)
        if not found:
            starts = [mp.mpc(self.ell - d, y) for y in (0.1, 0.05, 0.2, 0.5) for d in (0.5, 1.5, 2.5, 0, 1, 2)]
            for start in starts:
                try:
                    root = mp.findroot(self.characteristic, start, tol=tol, maxsteps=300)
                except (ValueError, ZeroDivisionError):
                    continue
                if abs(2 * root - mp.nint(2 * root.real)) < mp.mpf("1e-8"):
                    continue
                try:
                    ok = abs(self.characteristic(root)) < mp.mpf(10) ** (-mp.mp.dps // 2)
                except ZeroDivisionError:
                    ok = False
                if ok:
                    found.append(root)
                    break
        if not found:
            raise ArithmeticError("no MST root found")
        self.nu = found[-1]
        return self.nu

    def coefficients(self, nu):
        a = {0: mp.mpc(1)}
        for n in range(1, self.nmax + 1):
            a[n] = self.R(nu, n) * a[n - 1]
        for n in range(-1, -self.nmax - 1, -1):
            a[n] = self.L(nu, n) * a[n + 1]
        return a

    @staticmethod
    def _poch(x, n):
        return mp.gamma(x + n) / mp.gamma(x)

    def K(self, nu, a, r=0):
        e, k, t, s = self.eps, self.kap, self.tau, self.s
        ie = 1j * e
        pre = (mp.exp(1j * e * k) * (2 * e * k) ** (s - nu - r) * mp.mpf(2) ** (-s) * (1j) ** r
               * mp.gamma(1 - s - 2j * self.eps_p) * mp.gamma(r + 2 * nu + 2)
               / (mp.gamma(r + nu + 1 - s + ie) * mp.gamma(r + nu + 1 + 1j * t)
                  * mp.gamma(r + nu + 1 + s + ie)))
        up = mp.mpc(0)
        for n in range(r, self.nmax + 1):
            up += ((-1) ** n * mp.gamma(n + r + 2 * nu + 1) / mp.factorial(n - r)
                   * mp.gamma(n + nu + 1 + s + ie) / mp.gamma(n + nu + 1 - s - ie)
                   * mp.gamma(n + nu + 1 + 1j * t) / mp.gamma(n + nu + 1 - 1j * t) * a[n])
        down = mp.mpc(0)
        for n in range(-self.nmax, r + 1):
            down += ((-1) ** n / (mp.factorial(r - n) * self._poch(r + 2 * nu + 2, n))
                     * self._poch(nu + 1 + s - ie, n) / self._poch(nu + 1 - s + ie, n) * a[n])
        return pre * up / down

    def amplitudes(self, r=0):
        nu = self.nu
        e, s, w = self.eps, self.s, self.omega
        ie = 1j * e
        a = self.coefficients(nu)
        am = {n: a[-n] for n in a}  # a_n^{-nu-1} = a_{-n}^{nu}
        nup = -nu - 1
        Kp = self.K(nu, a, r)
        Km = self.K(nup, am, r)
        total = mp.fsum(a.values())
        Aplus = (mp.exp(-mp.pi * e / 2) * mp.exp(1j * mp.pi * (nu + 1 - s) / 2)
                 * mp.mpf(2) ** (-1 + s - ie) * mp.gamma(nu + 1 - s + ie) / mp.gamma(nu + 1 + s - ie) * total)
        Aminus = (mp.mpf(2) ** (-1 - s + ie) * mp.exp(-1j * mp.pi * (nu + 1 + s) / 2) * mp.exp(-mp.pi * e / 2)
                  * mp.fsum((-1) ** n * self._poch(nu + 1 + s - ie, n) / self._poch(nu + 1 - s + ie, n) * a[n]
                            for n in a))
        Binc = (Kp - 1j * mp.exp(-1j * mp.pi * nu) * mp.sin(mp.pi * (nu - s + ie))
                / mp.sin(mp.pi * (nu + s - ie)) * Km) * Aplus / w
        Bref = (Kp + 1j * mp.exp(1j * mp.pi * nu) * Km) * Aminus / w ** (1 + 2 * s)
        Btrans = (e * self.kap / w) ** (2 * s) * total
        return {"Binc": Binc, "Bref": Bref, "Btrans": Btrans, "K_nu": Kp, "K_mnu": Km}

    def ts_constant_sq(self):
        """|C|^2 for |s| = 2 in terms of Q = lambda + 2 (M = 1)."""
        w, a, m = self.omega, self.a, self.m
        Q = self.lam + 2
        u = a * w
        return ((Q * Q + 4 * u * m - 4 * u * u) * ((Q - 2) ** 2 + 36 * u * m - 36 * u * u)
                + (2 * Q - 1) * (96 * u * u - 48 * u * m) + 144 * w * w * (1 - a * a))

    def amplification(self, guess=None, r=0):
        self.solve_nu(guess)
        amp = self.amplitudes(r)
        w, a = self.omega, self.a
        rp = 1 + self.kap
        k = w - self.m * a / (2 * rp)
        epsH = self.kap / (4 * rp)
        ratio_ref = abs(amp["Bref"] / amp["Binc"]) ** 2
        Csq = self.ts_constant_sq()
        z_inf = ratio_ref * Csq / (256 * w ** 8) - 1
        hor = (2 * rp) ** 5 * k * (k * k + 4 * epsH ** 2) * (k * k + 16 * epsH ** 2) / w ** 5
        z_hor = -hor * abs(amp["Btrans"] / amp["Binc"]) ** 2
        return {"nu": self.nu, "lambda": self.lam, "Z_inf": z_inf, "Z_hor": z_hor,
                "k": k, "amp": amp}


def gain(a, omega, ell, m, dps=40, nmax=60, guess=None):
    """Amplitude reflection modulus |R| = sqrt(1+Z) of the Kerr exterior (both routes)."""
    set_precision(dps)
    res = MST(a, omega, ell, m, nmax=nmax).amplification(guess)
    return res
