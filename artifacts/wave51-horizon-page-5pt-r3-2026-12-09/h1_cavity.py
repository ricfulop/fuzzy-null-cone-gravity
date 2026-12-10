"""H1-R3: native Principal3D two-cell coproduct against the area-scaled braided cavity.

R2 compared the compressed native coproduct on the lowest (k0, rho) = (1/2, 1)
doublet x doublet block with a fixed-level SU(2)_q cavity at k = 4, q = e^{i pi/6}.
R3 scales the cavity level with the horizon, k(A) = p(A) - 2, so that
q_cav(A) = e^{i pi/p(A)} with p(A) = A//4 + 2, the same p that sets the native
deformation q_P = e^{-pi/p}.  Everything here runs in mpmath at PRECISION digits.

Measured per area:
  comm_defect                  || [E,F] - [2 J_z]_{q_cav} ||  (native block)
  adapted_intertwiner_defect   max_X || I X_native - X_cav I ||, with I = T N^{-1}
                               built from the native highest-weight vectors
                               (v_{1,+1} = |++>, v_{1,m-1} = F v_{1,m}/sqrt([2]_cav),
                               v_{0,0} = ker E on weight 0, unit norm, phase fixed by
                               the classical singlet)
  cg_intertwiner_defect        the same with R2's ordinary (q = 1) Clebsch-Gordan map
                               I = T C^T (diagnostic; carries an O(1/p) singlet-triplet
                               term, so it converges only as O(A^-1))
  leakage                      max_X || (1 - P) X P ||, the coproduct's exit from the block
  closed_form_defect           |[2]_{q_P} - [2]_{q_cav}| = 2 cosh(pi/p) - 2 cos(pi/p)
The k4_* columns repeat each measurement against R2's fixed k = 4 cavity.
"""
import mpmath as mp

PRECISION = 60
SHELLS = 2
I = mp.mpc(0, 1)


def p_of(area):
    return int(area) // 4 + 2


def _classical(k02, rho, nsh):
    k0 = mp.mpf(k02) / 2
    j2min = abs(k02)
    j2max = j2min + 2 * nsh
    basis = [(j2, m2) for j2 in range(j2min, j2max + 1, 2) for m2 in range(-j2, j2 + 1, 2)]
    idx = {b: i for i, b in enumerate(basis)}
    n = len(basis)
    lp, kzu, kp = mp.zeros(n), mp.zeros(n), mp.zeros(n)
    lz, kzd = [mp.mpf(0)] * n, [mp.mpf(0)] * n

    def a_coef(j):
        return -k0 * rho / (j * (j + 1))

    def c_coef(j):
        c2 = (j * j - k0 * k0) * (j * j + rho * rho) / (j * j * (4 * j * j - 1))
        return I * mp.sqrt(max(c2, 0))

    for (j2, m2), col in idx.items():
        j, m = mp.mpf(j2) / 2, mp.mpf(m2) / 2
        lz[col] = m
        if m2 + 2 <= j2:
            lp[idx[(j2, m2 + 2)], col] = mp.sqrt((j - m) * (j + m + 1))
        kzd[col] = -a_coef(j) * m
        if j2 - 2 >= j2min and abs(m2) <= j2 - 2:
            kzu[idx[(j2 - 2, m2)], col] = c_coef(j) * mp.sqrt(j * j - m * m)
        if j2 - 2 >= j2min and abs(m2 + 2) <= j2 - 2:
            kp[idx[(j2 - 2, m2 + 2)], col] += c_coef(j) * mp.sqrt((j - m) * (j - m - 1))
        if m2 + 2 <= j2:
            kp[idx[(j2, m2 + 2)], col] += -a_coef(j) * mp.sqrt((j - m) * (j + m + 1))
        if j2 + 2 <= j2max:
            kp[idx[(j2 + 2, m2 + 2)], col] += c_coef(j + 1) * mp.sqrt((j + m + 1) * (j + m + 2))
    return {"k0": k0, "rho": mp.mpf(rho), "n": n, "m2": [b[1] for b in basis], "Lp": lp, "Kp": kp,
            "Lz": mp.diag(lz), "Kz": mp.diag(kzd) + kzu + kzu.H, "lz": lz}


def _gfun(y, p):
    z = mp.pi * y / p
    ratio = mp.sinh(z) / z if z != 0 else mp.mpf(1)
    return ratio * (mp.pi / p) / mp.sinh(mp.pi / p)


def native_cell(p, nsh=SHELLS):
    """Single-cell q-deformed chiral generators of the f = (1/2, 1) principal series."""
    cl = _classical(1, 1, nsh)
    n = cl["n"]
    lp, kp, lz, kz = cl["Lp"], cl["Kp"], cl["Lz"], cl["Kz"]
    ap, am = (lp + I * kp) / 2, (lp.H + I * kp.H) / 2
    bp, bm = (lp - I * kp) / 2, (lp.H - I * kp.H) / 2
    u, kap = mp.zeros(n), [mp.mpf(0)] * n
    for m2 in sorted(set(cl["m2"])):
        sel = [i for i in range(n) if cl["m2"][i] == m2]
        block = mp.matrix(len(sel))
        for a, i in enumerate(sel):
            for b, j in enumerate(sel):
                block[a, b] = kz[i, j]
        w, v = mp.eighe(block)
        for a, i in enumerate(sel):
            kap[i] = w[a]
            for b, j in enumerate(sel):
                u[i, j] = v[a, b]
    a_val = [(cl["lz"][i] + I * kap[i]) / 2 for i in range(n)]
    b_val = [mp.conj(x) for x in a_val]
    ja = (cl["k0"] + I * cl["rho"] - 1) / 2
    phi = [mp.sqrt(_gfun(ja - x, p) * _gfun(ja + x + 1, p)) for x in a_val]
    lq = -mp.pi / p

    def func(values):
        return u * mp.diag(values) * u.H

    fa, fb = func(phi), func([mp.conj(x) for x in phi])
    return {"EA": ap * fa, "FA": fa * am, "Az": (lz + I * kz) / 2,
            "EB": bp * fb, "FB": fb * bm, "Bz": (lz - I * kz) / 2,
            "qA": func([mp.exp(lq * x) for x in a_val]), "qAi": func([mp.exp(-lq * x) for x in a_val]),
            "qB": func([mp.exp(lq * x) for x in b_val]), "qBi": func([mp.exp(-lq * x) for x in b_val]),
            "n": n}


def _kron(a, b):
    out = mp.zeros(a.rows * b.rows, a.cols * b.cols)
    for i in range(a.rows):
        for j in range(a.cols):
            if a[i, j] == 0:
                continue
            for k in range(b.rows):
                for m in range(b.cols):
                    out[i * b.rows + k, j * b.cols + m] = a[i, j] * b[k, m]
    return out


def _columns(x):
    """Columns of the m = -1/2 (index 0) and m = +1/2 (index 1) doublet states."""
    out = mp.zeros(x.rows, 2)
    for i in range(x.rows):
        out[i, 0], out[i, 1] = x[i, 0], x[i, 1]
    return out


def native_two_cell(p, nsh=SHELLS):
    """Compressed (E, F, Z) of the two-cell coproduct in basis (++, +-, -+, --) and the leakage."""
    c = native_cell(p, nsh)
    d = c["n"]
    eye = mp.eye(d)
    pairs = {
        "E": [(c["EA"], c["qA"]), (c["qAi"], c["EA"]), (c["EB"], c["qB"]), (c["qBi"], c["EB"])],
        "F": [(c["FA"], c["qA"]), (c["qAi"], c["FA"]), (c["FB"], c["qB"]), (c["qBi"], c["FB"])],
        "Z": [(c["Az"], eye), (eye, c["Az"]), (c["Bz"], eye), (eye, c["Bz"])],
    }
    sub = [d + 1, d, 1, 0]
    blocks, leak = [], []
    for name in ("E", "F", "Z"):
        cols = mp.zeros(d * d, 4)
        for x, y in pairs[name]:
            cols += _kron(_columns(x), _columns(y))
        ordered = mp.zeros(d * d, 4)
        for i in range(d * d):
            for j in range(4):
                ordered[i, j] = cols[i, 3 - j]
        block = mp.zeros(4)
        for a, i in enumerate(sub):
            for j in range(4):
                block[a, j] = ordered[i, j]
        rest = [i for i in range(d * d) if i not in sub]
        off = mp.zeros(len(rest), 4)
        for a, i in enumerate(rest):
            for j in range(4):
                off[a, j] = ordered[i, j]
        blocks.append(block)
        leak.append(_norm(off))
    return blocks, max(leak)


def _norm(m):
    return max(abs(x) for x in mp.svd_c(m, compute_uv=False))


def cavity_module(angle):
    """R2's braided half-cell basis T and the triplet+singlet root module at q = e^{i angle}."""
    q = mp.exp(I * angle)
    q2 = (q ** 2 - q ** -2) / (q - q ** -1)
    vectors = (mp.matrix([0, mp.sqrt(q), -1 / mp.sqrt(q), 0]) / mp.sqrt(2), mp.matrix([1, 0, 0, 0]),
               mp.matrix([0, 1 / mp.sqrt(q), mp.sqrt(q), 0]) / mp.sqrt(q2), mp.matrix([0, 0, 0, 1]))
    t = mp.zeros(4)
    for j, v in enumerate(vectors):
        for i in range(4):
            t[i, j] = v[i]
    e = mp.zeros(4)
    e[1, 2] = e[2, 3] = mp.sqrt(q2)
    ti = t ** -1
    ops = [t * e * ti, t * e.T * ti, t * mp.diag([0, 1, 0, -1]) * ti]
    return t, ops, mp.re(q2), ti.H * ti


def defects(native, angle):
    (e, f, z), _ = native
    t, cav, q2, metric = cavity_module(angle)
    comm = _norm(e * f - f * e - mp.diag([q2, 0, 0, -q2]))
    s = 1 / mp.sqrt(2)
    cg = mp.matrix([[0, 1, 0, 0], [s, 0, s, 0], [-s, 0, s, 0], [0, 0, 0, 1]])
    iso_cg = t * cg.T
    cg_defect = max(_norm(iso_cg * x - y * iso_cg) for x, y in zip((e, f, z), cav))
    root = mp.sqrt(q2)
    v1p = mp.matrix([1, 0, 0, 0])
    v10 = f * v1p / root
    v1m = f * v10 / root
    kernel = mp.matrix([0, e[0, 2], -e[0, 1], 0])
    kernel /= mp.norm(kernel)
    overlap = (kernel[1] - kernel[2]) / mp.sqrt(2)
    kernel *= abs(overlap) / overlap
    n = mp.zeros(4)
    for j, v in enumerate((kernel, v1p, v10, v1m)):
        for i in range(4):
            n[i, j] = v[i]
    iso = t * n ** -1
    adapted = max(_norm(iso * x - y * iso) for x, y in zip((e, f, z), cav))
    return {"comm": comm, "cg": cg_defect, "adapted": adapted,
            "metric": _norm(iso.H * metric * iso - mp.eye(4)), "iso_norm": _norm(iso),
            "singlet_lowering": mp.norm(f * kernel)}


def row(area):
    """One gate row at horizon area A with the area-scaled and fixed k = 4 cavities."""
    with mp.workdps(PRECISION):
        p = p_of(area)
        native = native_two_cell(p)
        scaled = defects(native, mp.pi / p)
        fixed = defects(native, mp.pi / 6)
        x = mp.pi / p
        closed = 2 * mp.cosh(x) - 2 * mp.cos(x)
        closed_k4 = 2 * mp.cosh(x) - mp.sqrt(3)
        out = {
            "A": int(area), "p": p, "level_k": p - 2, "dps": PRECISION,
            "comm_defect": float(scaled["comm"]),
            "adapted_intertwiner_defect": float(scaled["adapted"]),
            "cg_intertwiner_defect": float(scaled["cg"]),
            "leakage": float(native[1]),
            "closed_form_defect": float(closed),
            "k4_comm_defect": float(fixed["comm"]),
            "k4_cg_intertwiner_defect": float(fixed["cg"]),
            "k4_adapted_intertwiner_defect": float(fixed["adapted"]),
            "k4_closed_form_defect": float(closed_k4),
            "scaled_comm_p2": float(scaled["comm"] * p * p),
            "scaled_adapted_p2": float(scaled["adapted"] * p * p),
            "scaled_cg_p1": float(scaled["cg"] * p),
            "scaled_leakage_p1": float(native[1] * p),
            "adapted_metric_defect": float(scaled["metric"]),
            "adapted_iso_norm": float(scaled["iso_norm"]),
            "singlet_lowering_residual": float(scaled["singlet_lowering"]),
            "comm_digits": mp.nstr(scaled["comm"], 30),
            "adapted_digits": mp.nstr(scaled["adapted"], 30),
        }
    return out


def rows(exponents):
    return [row(2 ** e) for e in exponents]
