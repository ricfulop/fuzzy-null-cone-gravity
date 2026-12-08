"""Stage 3: 4D Weyl chirality, Koszul-graded doubled corner sewing and the area law, per design.

Chirality (3D-A, 3D-B, 3D-B1, all ten areas): Gamma_A = exp(2 pi i A_z), Gamma_B = exp(2 pi i B_z) on
f (x) f, f (x) f (x) f, g (x) f, g (x) f (x) f, g (x) g (x) f; mirror components (Gamma_B = -1), centrality
of Gamma_A, Gamma_B against the coproduct generators and the R-matrix, group-likeness, the space of
intertwiners f -> fbar, and the q-Casimir gap between f and fbar. Matter: the 48 left-handed Weyl
components (charges read from the W42-INV1 source as a literal, never executed) and their U(1)_Y and
U(1)_{B-L} anomaly sums.
Sewing: Temperley-Lieb link-state Grams of the doubled corner (A strands n_L, B strands n_R, 0..8) at
loop value delta = [2]_q for the bosonic, naive Fermi, full-word Koszul and graded tensor-product forms;
the Koszul identity; chains T_N = sym(G exp(-H)^N); one graviton puncture (Jones-Wenzl P_4 on four A
strands) with n_L, n_R in 0..6.
Area: S_tot = 2 log(singlet paths of N_cell spin-1/2 punctures; level k for A, untruncated for B)
+ 48 N_cell log 2 - log 2 + log(dim g (x) g); alpha_loc and exact subdivision.
Writes results/s3_chirality_sewing_area.json.
"""
from __future__ import annotations

import ast
import math

import common as C  # noqa: E402
import mpmath as mp
import numpy as np
import scipy.linalg as sla

AREAS = C.AREAS
REL = 1e-12
NMAX = C.LADDER["sewing_points_max"]
CHAIN_SECTORS = [tuple(x) for x in C.LADDER["sewing_chain_sectors"]]
CHAIN_N = C.LADDER["sewing_chain_n"]
MIXED_MAX = C.LADDER["mixed_graviton_fermions_max"]
CHIRAL_PRODUCTS = {"ff": ("f", "f"), "fff": ("f", "f", "f"), "gf": ("g", "f"), "gff": ("g", "f", "f"),
                   "ggf": ("g", "g", "f")}
EXACT_AREA_MAX = 4096
LOG_DIM_GG = math.log(100.0)


# ---------------------------------------------------------------------------
# Chirality
# ---------------------------------------------------------------------------
def gammas(m: dict):
    wa, wb = C.weights(m)
    return np.diag(np.exp(2j * math.pi * wa)), np.diag(np.exp(2j * math.pi * wb))


def chirality_row(kind: str, area: int) -> dict:
    p = C.p_primary(area)
    row = {"area": area, "p": p, "products": {}}
    mirror = 0
    central = 0.0
    grouplike = 0.0
    for label, names in CHIRAL_PRODUCTS.items():
        m = C.product(names, p, kind)
        ga, gb = gammas(m)
        n_mirror = int(np.sum(np.abs(np.diag(gb) + 1.0) < 1e-9))
        mirror += n_mirror
        for key in C.KEYS:
            central = max(central, C.opnorm(ga @ m[key] - m[key] @ ga), C.opnorm(gb @ m[key] - m[key] @ gb))
        parity = np.diag(ga @ gb).real
        row["products"][label] = {"dim": int(m["Az"].shape[0]), "mirror_components": n_mirror,
                                  "fermion_parity_values": sorted({int(round(v)) for v in parity})}
    for n1, n2 in (("f", "f"), ("g", "f")):
        m1, m2 = C.particle(n1, p, kind), C.particle(n2, p, kind)
        r = C.r_double(m1, m2, p, kind)
        m12 = C.coprod(m1, m2, p, kind)
        ga, gb = gammas(m12)
        g1a, g1b = gammas(m1)
        g2a, g2b = gammas(m2)
        central = max(central, C.opnorm(ga @ r - r @ ga), C.opnorm(gb @ r - r @ gb))
        grouplike = max(grouplike, C.opnorm(ga - np.kron(g1a, g2a)), C.opnorm(gb - np.kron(g1b, g2b)))
    f, fb = C.particle("f", p, kind), C.particle("fbar", p, kind)
    eqs = []
    for key in C.KEYS:
        # T X_f - X_fbar T = 0 for T in C^(2x2): vec(T X) = (X^T (x) I) vec(T), vec(Y T) = (I (x) Y) vec(T)
        mat = np.kron(f[key].T, np.eye(2)) - np.kron(np.eye(2), fb[key])
        eqs.append(mat)
    stack = np.vstack(eqs)
    sv = np.linalg.svd(stack, compute_uv=False)
    row["weyl_intertwiner_dim"] = int(4 - np.sum(sv > 1e-10 * max(1.0, sv[0])))

    def cas(m, sec):
        z = np.diag(m[sec + "z"]).real
        return m["F" + sec] @ m["E" + sec] + np.diag([C.qnum(x, p, kind) * C.qnum(x + 1, p, kind) for x in z])

    ca_f, ca_fb = cas(f, "A"), cas(fb, "A")
    cb_f, cb_fb = cas(f, "B"), cas(fb, "B")
    scalar_dev = max(float(np.max(np.abs(c - c[0, 0] * np.eye(2)))) for c in (ca_f, ca_fb, cb_f, cb_fb))
    row["casimir"] = {"C_A_f": float(ca_f[0, 0].real), "C_A_fbar": float(ca_fb[0, 0].real),
                      "C_B_f": float(cb_f[0, 0].real), "C_B_fbar": float(cb_fb[0, 0].real),
                      "scalar_dev": scalar_dev}
    row["casimir_gap"] = abs(float(ca_f[0, 0].real) - float(ca_fb[0, 0].real))
    row["mirror_components_total"] = mirror
    row["centrality_residual"] = central
    row["grouplike_residual"] = grouplike
    return row


def inv1_field_charges() -> dict:
    """FIELD_CHARGES literal of W42-INV1 algebra.py, parsed with ast (the file is not executed)."""
    with open(C.INV1_DIR / "algebra.py", "r", encoding="utf-8") as handle:
        tree = ast.parse(handle.read())
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(getattr(t, "id", None) == "FIELD_CHARGES" for t in node.targets):
            return ast.literal_eval(node.value)
    raise AssertionError("FIELD_CHARGES not found")


def matter_check() -> dict:
    sums = C.anomaly_sums()
    inv1 = inv1_field_charges()
    names = {"Q": "Q", "u^c": "u", "d^c": "d", "L": "L", "e^c": "e", "nu^c": "n"}
    agree = all(inv1[names[n]][0] == y and inv1[names[n]][1] - 3 * inv1[names[n]][2] == bl
                for (n, _mult, y, bl) in C.SM16)
    zero = all(sums[k] == 0 for k in ("sum_6Y", "sum_6Y_cubed", "sum_3BL", "sum_3BL_cubed"))
    return {"sums": sums, "inv1_charges_agree": bool(agree), "anomaly_sums_zero": bool(zero and agree
                                                                                       and sums["components"] == 48)}


# ---------------------------------------------------------------------------
# Temperley-Lieb link states (at most one through-line), as in W43-FUSION-B
# ---------------------------------------------------------------------------
def link_states(npts: int, defects: int) -> list:
    if npts == 0:
        return [((), ())] if defects == 0 else []
    out = []
    if defects > 0:
        for arcs, defs in link_states(npts - 1, defects - 1):
            out.append((tuple((x + 1, y + 1) for (x, y) in arcs), (0,) + tuple(d + 1 for d in defs)))
    for partner in range(1, npts, 2):
        for inner, _idef in link_states(partner - 1, 0):
            for outer, odef in link_states(npts - partner - 1, defects):
                arcs = [(0, partner)] + [(x + 1, y + 1) for (x, y) in inner]
                arcs += [(x + partner + 1, y + partner + 1) for (x, y) in outer]
                out.append((tuple(sorted(arcs)), tuple(d + partner + 1 for d in odef)))
    return out


def partners(state) -> dict:
    pm = {}
    for x, y in state[0]:
        pm[x] = y
        pm[y] = x
    return pm


def closed_loops(a, b, npts: int) -> int:
    pa, pb = partners(a), partners(b)
    seen = [False] * npts
    for d in a[1]:
        cur, use_b = d, True
        while True:
            seen[cur] = True
            nxt = pb.get(cur) if use_b else pa.get(cur)
            if nxt is None:
                break
            seen[nxt] = True
            cur, use_b = nxt, not use_b
    count = 0
    for start in range(npts):
        if seen[start]:
            continue
        count += 1
        cur, use_a = start, True
        while True:
            seen[cur] = True
            nxt = pa[cur] if use_a else pb[cur]
            seen[nxt] = True
            use_a = not use_a
            cur = nxt
            if cur == start and use_a:
                break
    return count


_LOOPS: dict = {}


def loop_matrix(npts: int):
    if npts not in _LOOPS:
        states = link_states(npts, npts % 2)
        _LOOPS[npts] = (states, np.array([[closed_loops(a, b, npts) for b in states] for a in states]))
    return _LOOPS[npts]


def nest_sign(state) -> int:
    nested = sum((y - x - 1) // 2 for (x, y) in state[0])
    shift = state[1][0] // 2 if state[1] else 0
    return -1 if (nested + shift) % 2 else 1


def gram_matrix(npts: int, delta: float) -> np.ndarray:
    _states, lm = loop_matrix(npts)
    return np.sign(delta) ** lm * abs(delta) ** lm.astype(float)


def tl_generator(states, i: int, delta: float) -> np.ndarray:
    index = {s: n for n, s in enumerate(states)}
    e = np.zeros((len(states), len(states)))
    for col, s in enumerate(states):
        pm = partners(s)
        arcs, defs = list(s[0]), list(s[1])
        if pm.get(i) == i + 1:
            e[col, col] += delta
            continue
        di, dj = i in defs, (i + 1) in defs
        if di and dj:
            continue
        if di or dj:
            moved, paired = (i, i + 1) if di else (i + 1, i)
            q = pm[paired]
            arcs.remove((min(paired, q), max(paired, q)))
            arcs.append((i, i + 1))
            defs.remove(moved)
            defs.append(q)
        else:
            p_, q = pm[i], pm[i + 1]
            arcs.remove((min(i, p_), max(i, p_)))
            arcs.remove((min(i + 1, q), max(i + 1, q)))
            arcs += [(i, i + 1), (min(p_, q), max(p_, q))]
        new = (tuple(sorted(arcs)), tuple(sorted(defs)))
        if new not in index:
            raise AssertionError("TL action left the standard module")
        e[index[new], col] += 1.0
    return e


def chebyshev(delta: float, n: int) -> list:
    vals = [0.0, 1.0]
    for _ in range(n - 1):
        vals.append(delta * vals[-1] - vals[-2])
    return vals


def jones_wenzl(states, delta: float, strands: int = 4) -> np.ndarray:
    cheb = chebyshev(delta, strands + 1)
    proj = np.eye(len(states))
    for j in range(1, strands):
        e = tl_generator(states, j - 1, delta)
        proj = proj - (cheb[j] / cheb[j + 1]) * (proj @ e @ proj)
    return proj


def compressed_form(gram, proj) -> np.ndarray:
    u, s, _vt = np.linalg.svd(proj)
    rank = int(np.sum(s > 1e-9 * max(1.0, float(s[0]) if len(s) else 1.0)))
    q = u[:, :rank]
    return q.T @ gram @ q


def inertia(mat) -> dict:
    vals = np.linalg.eigvalsh(0.5 * (mat + mat.T))
    if len(vals) == 0:
        return {"dim": 0, "ghosts": 0, "min_rel_eig": 0.0}
    scale = float(np.max(np.abs(vals)))
    return {"dim": int(len(vals)), "ghosts": int(np.sum(vals < -REL * scale)), "min_rel_eig": float(vals[0] / scale)}


def tri(n: int) -> int:
    return n * (n - 1) // 2


def sgn(e: int) -> int:
    return -1 if e % 2 else 1


FORMS = ("b", "f_naive", "f_fullword", "f_graded")


def form_signs(n_l: int, n_r: int) -> dict:
    return {"f_naive": 1, "f_fullword": sgn(tri(n_l + n_r)), "f_graded": sgn(tri(n_l) + tri(n_r))}


def sectors_at(delta: float) -> dict:
    rows = []
    kos = 0.0
    for n_l in range(NMAX + 1):
        for n_r in range(NMAX + 1):
            if n_l + n_r == 0:
                continue
            st_l, _ = loop_matrix(n_l)
            st_r, _ = loop_matrix(n_r)
            gb = np.kron(gram_matrix(n_l, delta), gram_matrix(n_r, delta))
            gn = np.kron(gram_matrix(n_l, -delta), gram_matrix(n_r, -delta))
            s = np.kron(np.array([nest_sign(x) for x in st_l], dtype=float),
                        np.array([nest_sign(x) for x in st_r], dtype=float))
            ident = sgn(n_l // 2 + n_r // 2) * (s[:, None] * gb * s[None, :])
            kos = max(kos, float(np.max(np.abs(gn - ident))))
            signs = form_signs(n_l, n_r)
            row = {"n_L": n_l, "n_R": n_r, "dim": int(gb.shape[0]), "b": inertia(gb)}
            for name in ("f_naive", "f_fullword", "f_graded"):
                row[name] = inertia(signs[name] * gn)
            rows.append(row)
    return {"rows": rows, "koszul_identity_residual": kos}


def sector_hamiltonian(npts: int, loop: float):
    states, _ = loop_matrix(npts)
    gens = [tl_generator(states, i, loop) for i in range(npts - 1)]
    h = sum((np.eye(len(states)) - e / loop for e in gens), np.zeros((len(states), len(states))))
    return gens, h


def chains_at(delta: float) -> dict:
    out = {name: 1.0 for name in FORMS}
    selfadj = 0.0
    for (n_l, n_r) in CHAIN_SECTORS:
        signs = form_signs(n_l, n_r)
        for name in FORMS:
            loop = delta if name == "b" else -delta
            sign = 1 if name == "b" else signs[name]
            g = sign * np.kron(gram_matrix(n_l, loop), gram_matrix(n_r, loop))
            gl, hl = sector_hamiltonian(n_l, loop)
            gr, hr = sector_hamiltonian(n_r, loop)
            gl_g = gram_matrix(n_l, loop)
            gr_g = gram_matrix(n_r, loop)
            for e in gl:
                selfadj = max(selfadj, float(np.max(np.abs(gl_g @ e - e.T @ gl_g))))
            for e in gr:
                selfadj = max(selfadj, float(np.max(np.abs(gr_g @ e - e.T @ gr_g))))
            h = np.kron(hl, np.eye(hr.shape[0])) + np.kron(np.eye(hl.shape[0]), hr)
            td = sla.expm(-h)
            for n_chain in CHAIN_N:
                mat = g @ np.linalg.matrix_power(td, n_chain)
                vals = np.linalg.eigvalsh(0.5 * (mat + mat.T))
                out[name] = min(out[name], float(vals[0] / np.max(np.abs(vals))))
    return {"min_rel_eig": out, "tl_selfadjoint_err": selfadj}


def mixed_at(delta: float) -> dict:
    rows = []
    jw_err = 0.0
    for n_l in range(MIXED_MAX + 1):
        for n_r in range(MIXED_MAX + 1):
            npts = 4 + n_l
            states, _ = loop_matrix(npts)
            row = {"n_L": n_l, "n_R": n_r}
            signs = form_signs(n_l, n_r)
            for name in FORMS:
                loop = delta if name == "b" else -delta
                sign = 1 if name == "b" else signs[name]
                proj = jones_wenzl(states, loop)
                jw_err = max(jw_err, float(np.max(np.abs(proj @ proj - proj))))
                form_a = compressed_form(gram_matrix(npts, loop), proj)
                form = sign * np.kron(form_a, gram_matrix(n_r, loop))
                row[name] = inertia(form)
            rows.append(row)
    return {"rows": rows, "jw_idempotent_err": jw_err}


def sewing_row(kind: str, area: int) -> dict:
    p = C.p_primary(area)
    delta = C.qnum(2, p, kind)
    sec = sectors_at(delta)
    ch = chains_at(delta)
    mx = mixed_at(delta)
    ghosts = {f: sum(r[f]["ghosts"] for r in sec["rows"]) for f in FORMS}
    mixed_ghosts = {f: sum(r[f]["ghosts"] for r in mx["rows"]) for f in FORMS}
    negdef = {f: sorted([r["n_L"], r["n_R"]] for r in sec["rows"] if r[f]["ghosts"] == r[f]["dim"])
              for f in ("f_naive", "f_fullword")}
    return {"area": area, "p": p, "delta": delta, "ghosts": ghosts, "mixed_ghosts": mixed_ghosts,
            "koszul_identity_residual": sec["koszul_identity_residual"],
            "graded_gram_min_rel_eig": min(r["f_graded"]["min_rel_eig"] for r in sec["rows"]),
            "chain_min_rel_eig": ch["min_rel_eig"], "tl_selfadjoint_err": ch["tl_selfadjoint_err"],
            "jw_idempotent_err": mx["jw_idempotent_err"], "negative_definite_sectors": negdef,
            "sector_rows": sec["rows"] if area == AREAS[-1] else None,
            "mixed_rows": mx["rows"] if area == AREAS[-1] else None}


# ---------------------------------------------------------------------------
# Area
# ---------------------------------------------------------------------------
def propagate_log(k: int, steps: int, snaps: set) -> dict:
    length = min(k, steps) + 1
    v = np.zeros(length)
    v[0] = 1.0
    log_scale = 0.0
    out = {}
    for t in range(1, steps + 1):
        top_idx = min(t, length - 1) + 1
        nv = np.zeros(length)
        nv[1:top_idx] += v[:top_idx - 1]
        nv[:top_idx - 1] += v[1:top_idx]
        v = nv
        if t % 32 == 0 or t in snaps:
            top = float(v.max())
            v /= top
            log_scale += math.log(top)
        if t in snaps:
            out[t] = (v.copy(), log_scale)
    return out


def log_dot(s1, s2) -> float:
    v1, l1 = s1
    v2, l2 = s2
    n = min(len(v1), len(v2))
    return l1 + l2 + math.log(float(np.dot(v1[:n], v2[:n])))


def splits_of(n: int) -> list:
    return [("2:half", [n // 2, n - n // 2]), ("2:quarter", [n // 4, n - n // 4]),
            ("3:thirds", [n // 3, n // 3, n - 2 * (n // 3)]),
            ("3:half-quarter", [n // 2, n // 4, n - n // 2 - n // 4])]


def exact_counts(k: int, steps: int, snaps: set) -> dict:
    vec = [0] * (k + 1)
    vec[0] = 1
    out = {}
    for t in range(1, steps + 1):
        hi = min(t, k)
        new = [0] * (k + 1)
        for x in range(0, hi + 1):
            v = vec[x]
            if v:
                if x + 1 <= k:
                    new[x + 1] += v
                if x >= 1:
                    new[x - 1] += v
        vec = new
        if t in snaps:
            out[t] = list(vec)
    return out


@mp.workdps(40)
def log_paths_exact(kind: str, k: int, n: int):
    """log(singlet paths of n spin-1/2 punctures): Verlinde at level k for A, Catalan(n/2) otherwise."""
    if kind == "A":
        th = mp.pi / (k + 2)
        lead = n * mp.log(2 * mp.cos(th))
        tot = mp.mpf(0)
        for l in range(k + 1):
            ang = (l + 1) * th
            tot += (2 / mp.mpf(k + 2)) * mp.sin(ang) ** 2 * (mp.cos(ang) / mp.cos(th)) ** n
        return lead + mp.log(tot)
    h = n // 2
    return mp.loggamma(n + 1) - 2 * mp.loggamma(h + 1) - mp.log(h + 1)


def fermion_glue(parts: list) -> dict:
    n = sum(parts)
    direct = C.SPECIES * n - 1
    graded = (len(parts) - 1) + sum(C.SPECIES * x - 1 for x in parts)
    ungraded = sum(C.SPECIES * x - 1 for x in parts)
    return {"direct_log2": direct, "graded_log2": graded, "ungraded_log2": ungraded,
            "graded_dev_nats": abs(graded - direct) * math.log(2.0),
            "ungraded_dev_nats": abs(ungraded - direct) * math.log(2.0)}


def area_row(kind: str, area: int) -> dict:
    k = C.level_primary(area)
    n = C.n_cell_of_area(area)
    k_eff = k if kind == "A" else n
    sp = splits_of(n)
    snaps = {n}
    for _name, parts in sp:
        acc = 0
        for prt in parts:
            snaps.add(prt)
            acc += prt
            snaps.add(acc)
        snaps.add(n - parts[0])
    snaps.discard(0)
    st = propagate_log(k_eff, n, snaps)
    direct = st[n][1] + math.log(float(st[n][0][0]))
    devs = {}
    ferm = {}
    for name, parts in sp:
        if len(parts) == 2:
            devs[name] = abs(log_dot(st[parts[0]], st[parts[1]]) - direct)
        else:
            a, b, c = parts
            left = log_dot(st[a + b], st[c])
            right = log_dot(st[a], st[b + c])
            devs[name] = max(abs(left - direct), abs(right - direct), abs(left - right))
        ferm[name] = fermion_glue(parts)
    exact = float(log_paths_exact(kind, k, n))
    fermion_term = C.SPECIES * n * math.log(2.0) - math.log(2.0)
    row = {"area": area, "k": k, "N_cell": n, "log_paths_float": direct, "log_paths_exact": exact,
           "float_vs_exact": abs(direct - exact), "corner_subdivision_dev": devs, "fermion_glue": ferm,
           "fermion_term": fermion_term, "S_tot": 2.0 * exact + fermion_term + LOG_DIM_GG}
    if area <= EXACT_AREA_MAX:
        ex = exact_counts(k_eff, n, snaps)
        total = ex[n][0]
        exact_dev = 0
        for _name, parts in sp:
            if len(parts) == 2:
                g = sum(x * y for x, y in zip(ex[parts[0]], ex[parts[1]]))
            else:
                a, b, c = parts
                g = sum(x * y for x, y in zip(ex[a + b], ex[c]))
            exact_dev = max(exact_dev, abs(g - total))
        row["exact_integer_glue_max_abs_diff"] = int(exact_dev)
        row["exact_log_vs_float"] = abs(math.log(total) - direct)
    return row


def area_block(kind: str) -> dict:
    rows = [area_row(kind, a) for a in AREAS]
    s_tot = [r["S_tot"] for r in rows]
    alpha = (math.log(s_tot[-1]) - math.log(s_tot[-2])) / (math.log(AREAS[-1]) - math.log(AREAS[-2]))
    series = [(math.log(s_tot[i + 1]) - math.log(s_tot[i])) / (math.log(AREAS[i + 1]) - math.log(AREAS[i]))
              for i in range(len(AREAS) - 1)]
    corner = [2.0 * r["log_paths_exact"] for r in rows]
    alpha_corner = (math.log(corner[-1]) - math.log(corner[-2])) / (math.log(AREAS[-1]) - math.log(AREAS[-2]))
    sub_corner = max(max(r["corner_subdivision_dev"].values()) for r in rows)
    sub_fermion = max(max(v["graded_dev_nats"] for v in r["fermion_glue"].values()) for r in rows)
    return {"rows": rows, "alpha_local_top": alpha, "alpha_local_series": series, "corner_only_alpha_local_top": alpha_corner,
            "S_tot": s_tot, "S_tot_per_area": [s / a for s, a in zip(s_tot, AREAS)],
            "subdivision": {"corner_max_dev_nats": sub_corner, "fermion_graded_max_dev_nats": sub_fermion,
                            "fermion_ungraded_max_dev_nats": max(max(v["ungraded_dev_nats"] for v in r["fermion_glue"].values())
                                                                 for r in rows)},
            "subdivision_max_dev_nats": max(sub_corner, sub_fermion),
            "float_vs_exact_max": max(r["float_vs_exact"] for r in rows),
            "exact_integer_glue_max_abs_diff": max(r.get("exact_integer_glue_max_abs_diff", 0) for r in rows)}


def main() -> dict:
    out: dict = {"stage": "s3_chirality_sewing_area"}
    matter = matter_check()
    out["matter"] = matter
    for kind in C.KINDS:
        chi = [chirality_row(kind, a) for a in AREAS]
        sew = [sewing_row(kind, a) for a in AREAS]
        area = area_block(kind)
        graded_total = sum(r["ghosts"]["f_graded"] + r["mixed_ghosts"]["f_graded"] for r in sew)
        chain_min = min(min(r["chain_min_rel_eig"]["f_graded"], r["graded_gram_min_rel_eig"]) for r in sew)
        out[kind] = {
            "chirality_rows": chi, "sewing_rows": sew, "area": area,
            "chirality": {"mirror_components_total": sum(r["mirror_components_total"] for r in chi),
                          "centrality_residual_max": max(r["centrality_residual"] for r in chi),
                          "grouplike_residual_max": max(r["grouplike_residual"] for r in chi),
                          "weyl_intertwiner_dim": max(r["weyl_intertwiner_dim"] for r in chi),
                          "casimir_gap_min": min(r["casimir_gap"] for r in chi),
                          "casimir_scalar_dev_max": max(r["casimir"]["scalar_dev"] for r in chi),
                          "anomaly_sums_zero": matter["anomaly_sums_zero"]},
            "sewing": {"graded_ghosts_total": int(graded_total), "graded_chain_min_rel_eig": chain_min,
                       "koszul_identity_residual_max": max(r["koszul_identity_residual"] for r in sew),
                       "naive_ghosts_per_area": [r["ghosts"]["f_naive"] for r in sew],
                       "fullword_ghosts_per_area": [r["ghosts"]["f_fullword"] for r in sew],
                       "bosonic_ghosts_per_area": [r["ghosts"]["b"] for r in sew],
                       "mixed_naive_ghosts_per_area": [r["mixed_ghosts"]["f_naive"] for r in sew],
                       "mixed_fullword_ghosts_per_area": [r["mixed_ghosts"]["f_fullword"] for r in sew],
                       "mixed_graded_ghosts_total": sum(r["mixed_ghosts"]["f_graded"] for r in sew),
                       "naive_negative_definite_sectors_top": sew[-1]["negative_definite_sectors"]["f_naive"],
                       "fullword_negative_definite_sectors_top": sew[-1]["negative_definite_sectors"]["f_fullword"],
                       "naive_chain_min_rel_eig": min(r["chain_min_rel_eig"]["f_naive"] for r in sew),
                       "fullword_chain_min_rel_eig": min(r["chain_min_rel_eig"]["f_fullword"] for r in sew),
                       "tl_selfadjoint_max": max(r["tl_selfadjoint_err"] for r in sew),
                       "jw_idempotent_max": max(r["jw_idempotent_err"] for r in sew)},
        }
    C.write_json(C.RESULTS / "s3_chirality_sewing_area.json", out)
    a, b = out["A"], out["B"]
    C.record_decision("S3", "Weyl chirality carried by the central group-like pair Gamma_A, Gamma_B",
                      "A_z and B_z are primitive, so exp(2 pi i A_z) and exp(2 pi i B_z) are group-like and central on "
                      "integer-or-half-integer weight modules; products of left-handed fermions and gravitons have "
                      "integer B weights, so Gamma_B = +1 and no (0, 1/2) component can appear",
                      f"mirror components A={a['chirality']['mirror_components_total']}, B={b['chirality']['mirror_components_total']}; "
                      f"intertwiners f -> fbar={max(a['chirality']['weyl_intertwiner_dim'], b['chirality']['weyl_intertwiner_dim'])}; "
                      f"Casimir gap min={min(a['chirality']['casimir_gap_min'], b['chirality']['casimir_gap_min']):.4f}; "
                      f"anomaly sums zero={matter['anomaly_sums_zero']}")
    C.record_decision("S3", "doubled corner sewing gated on the graded tensor-product pairing",
                      "the Koszul sign of a tensor product of two fermion strings is (-1)^(tri(n_L) + tri(n_R)) in the "
                      "graded tensor product; the full-word sign (-1)^tri(n_L + n_R) differs by (-1)^(n_L n_R) and is "
                      "a diagnostic",
                      f"graded ghosts A={a['sewing']['graded_ghosts_total']}, B={b['sewing']['graded_ghosts_total']}; "
                      f"naive ghosts per area A={a['sewing']['naive_ghosts_per_area'][0]}; full-word ghosts per area "
                      f"A={a['sewing']['fullword_ghosts_per_area'][0]}")
    C.record_decision("S3", "area law with two chiral corner sectors and 48 Weyl modes per cell",
                      "S_tot = 2 log(singlet paths) + 48 N_cell log 2 - log 2 + log 100; level-k paths for 3D-A, "
                      "untruncated paths for 3D-B (real q has no truncation)",
                      f"alpha_loc A={a['area']['alpha_local_top']:.6f}, B={b['area']['alpha_local_top']:.6f}; subdivision "
                      f"max={max(a['area']['subdivision_max_dev_nats'], b['area']['subdivision_max_dev_nats']):.2e} nats")
    return out


if __name__ == "__main__":
    res = main()
    print("matter", res["matter"])
    for kind in C.KINDS:
        blk = res[kind]
        print(kind, "chirality", blk["chirality"])
        print("   sewing", {k: v for k, v in blk["sewing"].items() if not isinstance(v, list) or len(v) < 12})
        print("   area alpha", blk["area"]["alpha_local_top"], "corner", blk["area"]["corner_only_alpha_local_top"],
              "sub", blk["area"]["subdivision_max_dev_nats"], "float vs exact", blk["area"]["float_vs_exact_max"],
              "int glue", blk["area"]["exact_integer_glue_max_abs_diff"])
