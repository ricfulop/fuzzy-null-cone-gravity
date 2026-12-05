"""Positive and negative controls of the frozen design gate (P1, P2, N3 here; P3 in geometry.py;
N1, N2 are run through the same check code in checks.py)."""
import common  # noqa: F401
import mpmath as mp
import sympy as sp
import sugra
import vacuum
import cfi_model as cm


def dgkt_point(m=1, h0=1, e=(-1, -1, -1)):
    """DGKT SUSY point at e0 = 0 (zero axions): e_i t_i = E = -3 m P / 5."""
    P = mp.sqrt(mp.mpf(-125) * e[0] * e[1] * e[2] / (27 * m ** 3))
    E = -3 * m * P / 5
    t = [E / ei for ei in e]
    return P, E, t


def p1_dgkt_rigid(dps=100, e=(-1, -2, -4)):
    """T6/Z3^2: K = -4 log(S+Sbar) - sum log(T+Tbar); W = i h0 S + i sum e_i T_i + i m T1 T2 T3."""
    mp.mp.dps = dps
    m, h0 = 1, 1
    P, E, t = dgkt_point(m, h0, e)
    s = 8 * m * P / (5 * h0)

    def W_of(z):
        S, T1, T2, T3 = z
        return sp.I * h0 * S + sp.I * (e[0] * T1 + e[1] * T2 + e[2] * T3) + sp.I * m * T1 * T2 * T3
    model = sugra.Model(["S", "T1", "T2", "T3"], [4, 1, 1, 1], W_of)
    phi = [mp.mpc(s, 0)] + [mp.mpc(x, 0) for x in t]
    F = max(abs(x) for x in model.fterms(phi))
    direct, V0 = model.masses_direct(phi)
    ferm, mus = model.masses_fermion(phi)
    expected = [70, 88] + [10, 18] * 3
    dev = max(abs(x - y) for x, y in zip(sorted(direct), sorted(expected)))
    # DGKT scaling: rescale e -> n e at fixed m, h0: t ~ n^(1/2), s ~ n^(3/2); vol ~ n^(3/2), e^-phi ~ n^(3/4)
    scal = []
    for n in (1, 10, 100):
        Pn, En, tn = dgkt_point(m, h0, tuple(n * x for x in e))
        sn = 8 * m * Pn / (5 * h0)
        vol = tn[0] * tn[1] * tn[2]
        # T6/Z3^2: e^{-phi4} ~ s (4 log), e^{-phi} = e^{-phi4} / sqrt(vol) up to constants
        scal.append((n, vol, sn / mp.sqrt(vol)))
    vol_exp = mp.log(scal[2][1] / scal[0][1]) / mp.log(100)
    ephi_exp = mp.log(scal[2][2] / scal[0][2]) / mp.log(100)
    return {"fterm_max_abs": F, "m2L2_direct": direct, "m2L2_fermion": ferm, "route_agreement": sugra.agree(direct, ferm),
            "expected": expected, "max_dev_from_expected": dev, "n_massless": sum(1 for x in direct if abs(x) < 1e-20),
            "bf_ok": min(direct) >= -mp.mpf(9) / 4, "vol_exponent": vol_exp, "e_minus_phi_exponent": ephi_exp}


def p2_fhi_isotropic(h=8, dps=100):
    """FHI 1912.03317 Example 2: isotropic 3-field truncation (weights 1, 3, 3) at lambda0 = 1 (q = h)."""
    mp.mp.dps = dps
    fl = cm.cfi_fluxes(h, q_shift=0)
    hh = mp.mpf(h)
    lam = mp.mpf(80) ** (-mp.mpf(1) / 3)
    lam0 = mp.mpf(1)
    a, b, m, h0, c2 = 16, 4, 4, -12 * hh, -hh
    t = mp.sqrt(5 * h0 ** 2 * lam * (lam + lam0 - 1) / (3 * a ** 2))
    v = (lam + lam0) * h0 / (3 * a)
    s = -2 * h0 * m * lam * t / (3 * a ** 2)
    u = 3 * a * s / b
    rhs = mp.mpf(3) * c2 / a * (3 * h0 - 7 * a * v) - mp.mpf(3) * m / a * v * (3 * h0 - 8 * a * v)
    sigma = rhs / (3 * a)
    Wfull = vacuum.W_cfi(fl)

    def W_of(z):
        S, U, T = z
        return Wfull([S, U, U, U, T, T, T])
    model = sugra.Model(["S", "U", "T"], [1, 3, 3], W_of)
    phi = [mp.mpc(s, sigma), mp.mpc(u, 0), mp.mpc(t, v)]
    F = max(abs(x) for x in model.fterms(phi))
    direct, V0 = model.masses_direct(phi)
    ferm, _ = model.masses_fermion(phi)
    r159 = mp.sqrt(159)
    expected = sorted([(47 + r159) / 3, (47 - r159) / 3, 4 + mp.sqrt(6), 4 - mp.sqrt(6), -2, 0])
    dev = max(abs(x - y) for x, y in zip(sorted(direct), expected))
    # cubic check: lambda = 80^(-1/3) solves cubice at lambda0 = 1, kappa = 0
    cub = 160 * lam ** 3 + lam0 ** 2 * (lam0 - 3)
    return {"fterm_max_abs": F, "cubic_residual": cub, "m2L2_direct": direct, "m2L2_fermion": ferm,
            "route_agreement": sugra.agree(direct, ferm), "expected": expected, "max_dev_from_expected": dev}


def n3_dgkt_nonrigid(dps=100, e=(-1, -2, -4)):
    """DGKT on T6/Z2xZ2 with S, U1..3, T1..3 (K weights 1): expected extra {0, -2} three times."""
    mp.mp.dps = dps
    m, h0, hk = 1, 1, (-1, -2, -3)
    P, E, t = dgkt_point(m, h0, e)
    s = 2 * m * P / (5 * h0)
    u = [-h0 * s / x for x in hk]

    def W_of(z):
        S, U1, U2, U3, T1, T2, T3 = z
        return (sp.I * h0 * S - sp.I * (hk[0] * U1 + hk[1] * U2 + hk[2] * U3)
                + sp.I * (e[0] * T1 + e[1] * T2 + e[2] * T3) + sp.I * m * T1 * T2 * T3)
    model = sugra.Model(vacuum.FIELDS, [1] * 7, W_of)
    phi = [mp.mpc(s, 0)] + [mp.mpc(x, 0) for x in u] + [mp.mpc(x, 0) for x in t]
    F = max(abs(x) for x in model.fterms(phi))
    direct, V0 = model.masses_direct(phi)
    ferm, _ = model.masses_fermion(phi)
    expected = sorted([70, 88] + [10, 18] * 3 + [0, -2] * 3)
    dev = max(abs(x - y) for x, y in zip(sorted(direct), expected))
    nzero = sum(1 for x in direct if abs(x) < mp.mpf(10) ** -20)
    # exact shift symmetries: any (Im S, Im U) shift v with h0 v0 = sum_k h_k v_k leaves W invariant
    zs = model.z
    eps = sp.symbols("eps", real=True)
    exact = []
    for vec in ([hk[0], h0, 0, 0], [0, hk[1], -hk[0], 0], [0, 0, hk[2], -hk[1]]):
        sh = {zs[j]: zs[j] + sp.I * eps * vec[j] for j in range(4)}
        exact.append(sp.expand(model.W.subs(sh, simultaneous=True) - model.W) == 0)
    return {"fterm_max_abs": F, "m2L2_direct": direct, "m2L2_fermion": ferm,
            "route_agreement": sugra.agree(direct, ferm), "expected": expected, "max_dev_from_expected": dev,
            "n_massless": nzero, "n_exact_shift_symmetries": sum(exact)}


if __name__ == "__main__":
    for f in (p1_dgkt_rigid, p2_fhi_isotropic, n3_dgkt_nonrigid):
        r = f(dps=60)
        print(f.__name__, {k: (mp.nstr(v, 8) if isinstance(v, mp.mpf) else ([mp.nstr(x, 8) for x in v] if isinstance(v, list) else v)) for k, v in r.items()})
