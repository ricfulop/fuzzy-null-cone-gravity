"""Global bounds for the represented quartic on the active unit sphere."""
import math

import numpy as np

FIELDS = ("lH", "lS", "lPQ", "lP1", "lP2")


def matrices(coupling, active):
    """Relax the constraints on the complex doublet Gram matrix.

    Cauchy bounds each overlap, and Young's inequality distributes the
    terms linear in overlaps. The phase of a squared overlap is minimized
    analytically. Its coefficient is zero for H–Phi_i in the pinned basis.
    """
    d = [coupling(name) for name in FIELDS]
    a = np.diag(d)

    def portal(i, j, value):
        a[i, j] += value / 2
        a[j, i] += value / 2

    for i, j, name in ((0, 1, "lHS"), (0, 2, "lHPQ"), (1, 2, "lSPQ"),
                       (1, 3, "lSP1"), (1, 4, "lSP2"),
                       (2, 3, "lPQP1"), (2, 4, "lPQP2")):
        portal(i, j, coupling(name))
    for i in (1, 2):
        portal(0, i + 2, coupling(f"lHP{i}_3") + min(0., coupling(f"lHP{i}_4")))
    portal(3, 4, coupling("lP12_3") + min(0., coupling("lP12_4")
           - math.hypot(coupling("lP12_5r"), coupling("lP12_5i"))))
    if active[3] and active[4]:
        for i, term in ((3, "lP12_6"), (4, "lP12_7")):
            mod = math.hypot(coupling(term + "r"), coupling(term + "i"))
            a[i, i] -= mod
            portal(3, 4, -mod)
        for i, terms in enumerate((("lHP12_3", "lHP12_4"), ("lSP12_",), ("lPQP12_",))):
            mod = sum(math.hypot(coupling(term + "r"), coupling(term + "i")) for term in terms)
            for j in (3, 4):
                portal(i, j, -mod)
    idx = np.flatnonzero(active)
    active_matrix = a[np.ix_(idx, idx)]
    negative = np.minimum(active_matrix, 0.)
    np.fill_diagonal(negative, np.diag(active_matrix))
    return negative, np.asarray(d)[idx]


def bracket(coupling, active):
    """Bound the global angular and radial minimum using one feasible axis."""
    a, diagonal = matrices(coupling, active)
    gersh_rows = 2 * a.diagonal() - np.abs(a).sum(axis=1)
    eigen = np.linalg.eigvalsh(a)
    minors = [np.linalg.det(a[:i, :i]) for i in range(1, len(a) + 1)]
    # On the real unit sphere sum(r_i) = 1/2, and sum(b_i r_i^2)
    # is bounded below by 1 / (4 sum(1/b_i)) for b_i > 0.
    low = (0.25 / np.sum(1 / gersh_rows) if min(gersh_rows) > 0
           else 0.25 * min(0., float(eigen[0])))
    return float(low), float(min(diagonal) / 4), float(min(minors)), float(min(gersh_rows))


def full_potential(c, h, singlet, pq, p1, p2):
    """Independent complex-coordinate evaluation, with engine sign convention."""
    z1, z2, z = np.vdot(h, p1), np.vdot(h, p2), np.vdot(p1, p2)
    r, s, p, a, b = [float(np.vdot(f, f).real) for f in (h, singlet, pq, p1, p2)]

    def linear(term, z):
        return 2 * (c(term + "r") * z.real + c(term + "i") * z.imag)

    return (c("lH") * r*r + c("lS") * s*s + c("lPQ") * p*p + c("lP1") * a*a
            + c("lP2") * b*b + c("lHS") * r*s + c("lHPQ") * r*p + c("lSPQ") * s*p
            + c("lSP1") * s*a + c("lSP2") * s*b + c("lPQP1") * p*a + c("lPQP2") * p*b
            + c("lHP1_3") * r*a + c("lHP2_3") * r*b + c("lHP1_4") * abs(z1)**2
            + c("lHP2_4") * abs(z2)**2 + c("lP12_3") * a*b + c("lP12_4") * abs(z)**2
            + linear("lP12_5", z*z) / 2 + linear("lP12_6", z)*a + linear("lP12_7", z)*b
            + linear("lHP12_3", z)*r + linear("lHP12_4", z1.conjugate()*z2)
            + linear("lSP12_", z)*s + linear("lPQP12_", z)*p)
