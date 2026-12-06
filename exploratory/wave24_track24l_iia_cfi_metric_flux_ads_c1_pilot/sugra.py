"""Generic N=1 supergravity engine for K = -sum_a n_a log(phi_a + phibar_a).

Two independent mass computations at a supersymmetric AdS point:
  (1) direct: finite-difference Hessian of V in real coordinates (mpmath, high precision);
  (2) fermion route: Takagi values mu of the canonical fermion mass matrix,
      m^2 L^2 = mu^2 + mu - 2 and mu^2 - mu - 2.
"""
import common  # noqa: F401
import mpmath as mp
import sympy as sp


class Model:
    def __init__(self, names, weights, W_of):
        """names: field names; weights: n_a; W_of: function(list of sympy symbols) -> sympy expr."""
        self.names = list(names)
        self.n = [sp.Integer(x) for x in weights]
        self.z = sp.symbols(" ".join("z_" + x for x in self.names))
        if len(self.names) == 1:
            self.z = (self.z,)
        self.W = sp.expand(W_of(list(self.z)))
        self.dW = [sp.diff(self.W, zz) for zz in self.z]
        self.ddW = [[sp.diff(self.dW[a], zz) for zz in self.z] for a in range(len(self.z))]
        mods = ["mpmath"]
        self.fW = sp.lambdify(self.z, self.W, modules=mods)
        self.fdW = [sp.lambdify(self.z, e, modules=mods) for e in self.dW]
        self.fddW = [[sp.lambdify(self.z, e, modules=mods) for e in row] for row in self.ddW]

    # ------------------------------------------------------------ potential
    def V(self, phi):
        W = self.fW(*phi)
        x = [mp.re(p) for p in phi]
        eK = mp.mpf(1)
        for xa, na in zip(x, self.n):
            eK /= (2 * xa) ** int(na)
        tot = -3 * abs(W) ** 2
        for a, (xa, na) in enumerate(zip(x, self.n)):
            Fa = 2 * xa * self.fdW[a](*phi) - int(na) * W
            tot += abs(Fa) ** 2 / int(na)
        return eK * tot

    def fterms(self, phi):
        W = self.fW(*phi)
        return [2 * mp.re(p) * self.fdW[a](*phi) - int(self.n[a]) * W for a, p in enumerate(phi)]

    def V_real(self, xs):
        phi = [mp.mpc(xs[2 * a], xs[2 * a + 1]) for a in range(len(self.names))]
        return self.V(phi)

    # ------------------------------------------------------------ masses
    def hessian_fd(self, phi, step=None):
        xs = []
        for p in phi:
            xs += [mp.re(p), mp.im(p)]
        n = len(xs)
        h = step if step is not None else mp.mpf(10) ** (-(mp.mp.dps // 4))
        H = mp.matrix(n, n)
        f0 = self.V_real(xs)
        for i in range(n):
            for j in range(i, n):
                if i == j:
                    xp = list(xs); xp[i] += h
                    xm = list(xs); xm[i] -= h
                    xp2 = list(xs); xp2[i] += 2 * h
                    xm2 = list(xs); xm2[i] -= 2 * h
                    val = (-self.V_real(xp2) + 16 * self.V_real(xp) - 30 * f0
                           + 16 * self.V_real(xm) - self.V_real(xm2)) / (12 * h * h)
                else:
                    def F(di, dj):
                        y = list(xs); y[i] += di * h; y[j] += dj * h
                        return self.V_real(y)
                    val = (F(1, 1) - F(1, -1) - F(-1, 1) + F(-1, -1)) / (4 * h * h)
                H[i, j] = val
                H[j, i] = val
        return H, f0

    def masses_direct(self, phi):
        H, V0 = self.hessian_fd(phi)
        n = H.rows
        Ginv_half = []
        for a, p in enumerate(phi):
            g = mp.sqrt(int(self.n[a])) / (2 * mp.re(p))  # sqrt of G_aa
            Ginv_half += [1 / g, 1 / g]
        M = mp.matrix(n, n)
        for i in range(n):
            for j in range(n):
                M[i, j] = H[i, j] * Ginv_half[i] * Ginv_half[j] / 2
        ev = mp.eigsy(M, eigvals_only=True)
        L2 = 3 / abs(V0)
        return sorted([e * L2 for e in ev]), V0

    def fermion_matrix(self, phi):
        W = self.fW(*phi)
        absW = abs(W)
        k = len(phi)
        N = mp.matrix(k, k)
        for a in range(k):
            for b in range(k):
                na, nb = int(self.n[a]), int(self.n[b])
                xa, xb = mp.re(phi[a]), mp.re(phi[b])
                val = 4 * xa * xb / mp.sqrt(na * nb) * self.fddW[a][b](*phi)
                val += ((1 if a == b else 0) - mp.sqrt(na * nb)) * W
                N[a, b] = val / absW
        return N

    def masses_fermion(self, phi):
        N = self.fermion_matrix(phi)
        k = N.rows
        NN = N * N.transpose_conj()
        ev = mp.eighe(NN, eigvals_only=True) if hasattr(mp, "eighe") else mp.eig(NN, left=False, right=False)
        mus = sorted([mp.sqrt(abs(mp.re(e))) for e in ev])
        out = []
        for mu in mus:
            out += [mu * mu + mu - 2, mu * mu - mu - 2]
        return sorted(out), mus


def agree(l1, l2):
    return max(abs(x - y) for x, y in zip(sorted(l1), sorted(l2)))
