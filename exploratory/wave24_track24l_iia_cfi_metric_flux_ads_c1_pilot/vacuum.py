"""Task 1: exact rederivation of the CFI section 6.2 SUSY AdS minimum and its full spectrum.

Exact (sympy, symbolic flux h):
  * all 14 real F-term equations D_Phi W = 0 of the anisotropic 7-field model vanish
    identically modulo  t^2 = (15/16) h^2 lam (lam + lam0 - 1)  and the cubic (CFI cubice);
  * W(S + i e, U_k - 4 i e, T) = W(S, U, T) identically (shift-symmetry certificate of the
    massless axion), with K independent of the axions.
Numerical (mpmath, 100 digits): 14 x 14 Hessian of V, canonical masses in AdS units,
independently cross-checked against the fermion (Takagi) route.
"""
import common
import mpmath as mp
import sympy as sp
import cfi_model as cm
import sugra

FIELDS = ["S", "U1", "U2", "U3", "T1", "T2", "T3"]


def W_cfi(fl):
    """CFI eq. (wa) as a function of the 7 complex fields."""
    def W_of(z):
        S, U, T = z[0], z[1:4], z[4:7]
        a, b, q = fl["a"], fl["b"], fl["q"]
        I = sp.I
        W = fl["e0"] + I * fl["h0"] * S
        for i in range(3):
            coeff = I * fl["e"][i] - a[i] * S - b[i][i] * U[i] - sum(b[i][j] * U[j] for j in range(3) if j != i)
            W += coeff * T[i] - I * fl["h"][i] * U[i]
        W += -q[0] * T[1] * T[2] - q[1] * T[0] * T[2] - q[2] * T[0] * T[1] + I * fl["m"] * T[0] * T[1] * T[2]
        return W
    return W_of


def cubic_coeffs(lam0, fl):
    """CFI eq. (cubice) with c1 = 0 (e_i = 0)."""
    a, m, h0, e0 = fl["a"][0], fl["m"], fl["h0"], fl["e0"]
    c1 = 0
    const = lam0 ** 2 * (lam0 - 3) + sp.Rational(27) * a ** 2 * (e0 * a - c1 * h0) / (m * h0 ** 3)
    return [160, 186 * (lam0 - 1), 27 * (lam0 - 1) ** 2, const]


def iso_point_symbolic(h, lam, t, fl):
    """Isotropic solution in terms of (h, lam, t); returns dict of real/imag parts (mu = Im U = 0)."""
    a, b, m, h0 = fl["a"][0], 4, fl["m"], fl["h0"]
    c2 = -fl["q"][0]
    lam0 = sp.Rational(3) * c2 * a / (m * h0)
    v = (lam + lam0) * h0 / (3 * a)                      # CFI eq. (newv)
    s = -2 * h0 * m * lam * t / (3 * a ** 2)             # CFI eq. (fixres) rewritten
    u = 3 * a * s / b                                    # CFI eq. (fixsu)
    c1 = 0
    rhs = 3 * c1 + sp.Rational(3) * c2 / a * (3 * h0 - 7 * a * v) - sp.Rational(3) * m / a * v * (3 * h0 - 8 * a * v)
    mu = 0
    sigma = (rhs - 3 * b * mu) / (3 * a)                 # CFI eq. (flatsu), isotropic
    return {"s": s, "sigma": sigma, "u": u, "mu": mu, "t": t, "v": v, "lam0": lam0}


def exact_certificate():
    """Symbolic-h proof that the isotropic CFI point solves all 7 complex F-terms."""
    h = sp.symbols("h", positive=True)
    lam, t = sp.symbols("lam t", positive=True)
    fl = cm.cfi_fluxes(h)
    P = iso_point_symbolic(h, lam, t, fl)
    lam0 = sp.simplify(P["lam0"])
    S = P["s"] + sp.I * P["sigma"]
    U = P["u"] + sp.I * P["mu"]
    T = P["t"] + sp.I * P["v"]
    zs = sp.symbols("zS zU1 zU2 zU3 zT1 zT2 zT3")
    W = sp.expand(W_cfi(fl)(list(zs)))
    vals = {zs[0]: S}
    for k in range(3):
        vals[zs[1 + k]] = U
        vals[zs[4 + k]] = T
    re_parts = [P["s"]] + [P["u"]] * 3 + [P["t"]] * 3
    W0 = sp.expand(W.subs(vals))
    tt_rel = t ** 2 - sp.Rational(15, 16) * h ** 2 * lam * (lam + lam0 - 1)
    cub = sum(c * lam ** (3 - k) for k, c in enumerate(cubic_coeffs(lam0, fl)))
    K = sp.FractionField(sp.QQ, h) if hasattr(sp, "FractionField") else None
    G = [sp.expand(tt_rel * h ** 2), sp.expand(cub * h ** 3)]
    residues = []
    for a in range(7):
        Fa = sp.expand(2 * re_parts[a] * sp.diff(W, zs[a]).subs(vals) - W0)
        for part in (sp.re(Fa), sp.im(Fa)):
            num = sp.numer(sp.together(sp.expand(part)))
            _, r = sp.reduced(sp.expand(num), G, t, lam, domain=sp.QQ.frac_field(h))
            residues.append(sp.simplify(r))
    # also check the isotropic t and s are positive and lam0 formula
    zero = all(r == 0 for r in residues)
    # shift-symmetry certificate along (Im S, Im U1, Im U2, Im U3) = (1, -4, -4, -4)
    eps = sp.symbols("eps", real=True)
    shift = {zs[0]: zs[0] + sp.I * eps}
    for k in range(3):
        shift[zs[1 + k]] = zs[1 + k] - 4 * sp.I * eps
    dW_shift = sp.expand(W.subs(shift, simultaneous=True) - W)
    # gauge-check of the other three axion directions: they do change W
    other = []
    for vec in ([0, 1, -1, 0], [0, 1, 1, -2], [1, 0, 0, 0]):
        sh = {zs[j]: zs[j] + sp.I * eps * vec[j] for j in range(4)}
        other.append(str(sp.factor(sp.expand(W.subs(sh, simultaneous=True) - W))))
    return {
        "lam0_of_h": str(lam0),
        "t_squared_relation": str(sp.factor(tt_rel)),
        "cubic": str(sp.factor(cub)),
        "point": {k: str(sp.factor(v)) for k, v in P.items()},
        "n_real_fterm_equations": len(residues),
        "fterm_residues_mod_ideal": [str(r) for r in residues],
        "fterms_vanish_identically": zero,
        "shift_vector_ImS_ImU": [1, -4, -4, -4],
        "W_shift_difference": str(dW_shift),
        "shift_symmetry_exact": dW_shift == 0,
        "other_axion_shifts_change_W": other,
    }


# ---------------------------------------------------------------- numerics

def admissible_roots(h, dps=100):
    mp.mp.dps = dps
    fl = cm.cfi_fluxes(h)
    lam0 = mp.mpf(h - 2) / h
    co = [mp.mpf(160), 186 * (lam0 - 1), 27 * (lam0 - 1) ** 2, lam0 ** 2 * (lam0 - 3)]
    roots = mp.polyroots(co, maxsteps=500, extraprec=400)
    out = []
    for r in roots:
        if abs(mp.im(r)) < mp.mpf(10) ** (-dps + 10):
            lr = mp.re(r)
            if lr > 0 and lr * (lr + lam0 - 1) > 0:
                out.append(lr)
    return fl, lam0, sorted(out), [mp.nstr(r, 30) for r in roots]


def point_numeric(h, lam, dps=100):
    mp.mp.dps = dps
    fl = cm.cfi_fluxes(h)
    hh = mp.mpf(h)
    lam0 = (hh - 2) / hh
    t = mp.sqrt(mp.mpf(15) / 16 * hh ** 2 * lam * (lam + lam0 - 1))
    a, b, m, h0, c2 = 16, 4, 4, -12 * hh, 2 - hh
    v = (lam + lam0) * h0 / (3 * a)
    s = -2 * h0 * m * lam * t / (3 * a ** 2)
    u = 3 * a * s / b
    rhs = mp.mpf(3) * c2 / a * (3 * h0 - 7 * a * v) - mp.mpf(3) * m / a * v * (3 * h0 - 8 * a * v)
    sigma = rhs / (3 * a)
    phi = [mp.mpc(s, sigma)] + [mp.mpc(u, 0)] * 3 + [mp.mpc(t, v)] * 3
    return fl, phi, {"lam": lam, "lam0": lam0, "t": t, "v": v, "s": s, "sigma": sigma, "u": u, "mu": mp.mpf(0)}


def gs_and_volume(P):
    """10d string coupling e^phi = (s u^3)^(-1/4) (t^3)^(1/2) (CFI eq. maldilaton), volume t^3."""
    e4 = (P["s"] * P["u"] ** 3) ** mp.mpf(-0.25)
    return e4 * P["t"] ** mp.mpf(1.5), e4, P["t"] ** 3


def cosmo2(P, fl):
    a, b, c2 = 16, 4, -fl["q"][0]
    lam, lam0, t = P["lam"], P["lam0"], P["t"]
    return -a * b ** 3 * lam0 ** 2 * (16 * lam + lam0 - 1) / (1920 * c2 ** 2 * t ** 3 * lam ** 3)


def s3_sectors(N):
    """Split the 7x7 fermion matrix into the S3 singlet (3x3) and one copy of the doublet (2x2)."""
    r3 = 1 / mp.sqrt(3)
    r2 = 1 / mp.sqrt(2)
    r6 = 1 / mp.sqrt(6)
    O = mp.matrix(7, 7)
    O[0, 0] = 1
    for k in range(3):
        O[1, 1 + k] = r3; O[2, 4 + k] = r3
    O[3, 1] = r2; O[3, 2] = -r2
    O[4, 4] = r2; O[4, 5] = -r2
    O[5, 1] = r6; O[5, 2] = r6; O[5, 3] = -2 * r6
    O[6, 4] = r6; O[6, 5] = r6; O[6, 6] = -2 * r6
    M = O * N * O.T
    off = max(abs(M[i, j]) for i in range(3) for j in range(3, 7))
    sing = mp.matrix([[M[i, j] for j in range(3)] for i in range(3)])
    dbl = mp.matrix([[M[i, j] for j in (3, 4)] for i in (3, 4)])
    dbl2 = mp.matrix([[M[i, j] for j in (5, 6)] for i in (5, 6)])
    return sing, dbl, dbl2, off


def takagi(N):
    NN = N * N.transpose_conj()
    ev = mp.eighe(NN, eigvals_only=True)
    return sorted([mp.sqrt(abs(mp.re(e))) for e in ev])


def spectrum_at(h, lam, dps=100, with_hessian=True):
    mp.mp.dps = dps
    fl, phi, P = point_numeric(h, lam, dps)
    model = sugra.Model(FIELDS, [1] * 7, W_cfi(fl))
    F = model.fterms(phi)
    fres = max(abs(x) for x in F)
    W0 = model.fW(*phi)
    V0 = model.V(phi)
    ferm, mus = model.masses_fermion(phi)
    out = {"h": h, "lam": lam, "point": P, "fterm_max_abs": fres, "W0": W0, "V0": V0,
           "V0_cosmo2": cosmo2(P, fl), "mus": mus, "m2L2_fermion_route": ferm}
    N = model.fermion_matrix(phi)
    sing, dbl, dbl2, off = s3_sectors(N)
    out["s3_offblock_max"] = off
    out["mus_singlet"] = takagi(sing)
    out["mus_doublet"] = takagi(dbl)
    out["mus_doublet_copy"] = takagi(dbl2)
    if with_hessian:
        direct, V0b = model.masses_direct(phi)
        out["m2L2_direct"] = direct
        out["route_agreement"] = sugra.agree(direct, ferm)
        # massless eigenvector of the canonical Hessian
        H, _ = model.hessian_fd(phi)
        G = []
        for a_, p in enumerate(phi):
            g = 1 / (2 * mp.re(p))
            G += [g, g]
        n = H.rows
        M = mp.matrix(n, n)
        for i in range(n):
            for j in range(n):
                M[i, j] = H[i, j] / (G[i] * G[j]) / 2 * 3 / abs(V0)
        ev, Q = mp.eigsy(M)
        idx = min(range(n), key=lambda k: abs(ev[k]))
        vec = [Q[i, idx] for i in range(n)]
        # back to coordinate displacements: delta x = vec / sqrt(G) up to normalisation
        disp = [vec[i] / G[i] for i in range(n)]
        big = max(range(n), key=lambda k: abs(disp[k]))
        disp = [x / disp[big] for x in disp]
        out["zero_mode_coordinate_direction"] = disp
        out["zero_mode_eigenvalue"] = ev[idx]
        out["canonical_mass_matrix"] = M
    return out


def spectrum_lambda0_one(h=8, dps=100):
    """Full 7-field model at lam0 = 1 (q = h): its S3-singlet sector must reproduce the FHI isotropic spectrum."""
    mp.mp.dps = dps
    fl = cm.cfi_fluxes(h, q_shift=0)
    hh = mp.mpf(h)
    lam = mp.mpf(80) ** (-mp.mpf(1) / 3)
    a, b, m, h0, c2 = 16, 4, 4, -12 * hh, -hh
    t = mp.sqrt(5 * h0 ** 2 * lam * lam / (3 * a ** 2))
    v = (lam + 1) * h0 / (3 * a)
    s = -2 * h0 * m * lam * t / (3 * a ** 2)
    u = 3 * a * s / b
    rhs = mp.mpf(3) * c2 / a * (3 * h0 - 7 * a * v) - mp.mpf(3) * m / a * v * (3 * h0 - 8 * a * v)
    sigma = rhs / (3 * a)
    model = sugra.Model(FIELDS, [1] * 7, W_cfi(fl))
    phi = [mp.mpc(s, sigma)] + [mp.mpc(u, 0)] * 3 + [mp.mpc(t, v)] * 3
    F = max(abs(x) for x in model.fterms(phi))
    N = model.fermion_matrix(phi)
    sing, dbl, dbl2, off = s3_sectors(N)
    mus_s = takagi(sing)
    mus_d = takagi(dbl)
    m2s = sorted([x * x + x - 2 for x in mus_s] + [x * x - x - 2 for x in mus_s])
    m2d = sorted([x * x + x - 2 for x in mus_d] + [x * x - x - 2 for x in mus_d])
    return {"fterm_max_abs": F, "lam": lam, "mus_singlet": mus_s, "mus_doublet": mus_d,
            "m2L2_singlet": m2s, "m2L2_doublet": m2d, "s3_offblock_max": off}


if __name__ == "__main__":
    import json, sys
    cert = exact_certificate()
    print(json.dumps({k: v for k, v in cert.items() if k != "point"}, indent=1)[:3000])
    fl, lam0, adm, allr = admissible_roots(8)
    print("h=8 roots", allr, "admissible", [mp.nstr(x, 20) for x in adm])
    r = spectrum_at(8, adm[0], dps=60)
    print("fres", mp.nstr(r["fterm_max_abs"], 5), "V0", mp.nstr(r["V0"], 20), "cosmo2", mp.nstr(r["V0_cosmo2"], 20))
    print("mus", [mp.nstr(x, 15) for x in r["mus"]])
    print("ferm", [mp.nstr(x, 15) for x in r["m2L2_fermion_route"]])
    print("direct", [mp.nstr(x, 15) for x in r["m2L2_direct"]])
    print("agree", mp.nstr(r["route_agreement"], 5), "s3off", mp.nstr(r["s3_offblock_max"], 5))
    print("sing", [mp.nstr(x, 15) for x in r["mus_singlet"]], "dbl", [mp.nstr(x, 15) for x in r["mus_doublet"]])
    print("zero dir", [mp.nstr(x, 10) for x in r["zero_mode_coordinate_direction"]])
