"""Stage 2 (Test B1, sewing and area): SU(2)_k corner with chiral edge fermions at the primary level.

Sewing, for every area rung (delta = [2]_q, q = exp(i pi/(k + 2))):
  * Temperley-Lieb link-state Grams on n = 2..14 interface points for
      (b)        bosonic loop value delta,
      (f-naive)  Fermi loop sign: loop value -delta, ungraded pairing (diagnostic),
      (f-graded) Fermi loop sign with the Koszul-graded pairing (-1)^(n(n-1)/2) G_naive (gating);
  * Koszul identity residual max |G_naive - (-1)^floor(n/2) S G_b S|, S_aa = (-1)^(nested arcs of a +
    floor(d_a/2)) with d_a the through-line position for odd n;
  * chains T_N = sym(G exp(-H_S)^N), N = 1..8, n = 10, for the three forms;
  * mixed graviton + fermion Grams: one spin-2 puncture (Jones-Wenzl P_4 on four strands) plus
    n_f = 0..10 fermion points, compressed to the image of P_4, for the three forms;
  * spin-1/2 F-block orthogonality.
Area: S_tot = log(singlet paths of N_cell spin-1/2 punctures) + 48 N_cell log 2 - log 2 + log(dim of the
H physical two-graviton sector); alpha_loc at the top two rungs; subdivision by path-concatenation gluing
of the corner and parity-graded gluing of the fermion modes. Writes results/s2_b1_sewing_area.json.
"""
from __future__ import annotations

import math

import common as C  # noqa: E402
import mpmath as mp
import numpy as np
import scipy.linalg as sla

AREAS = C.AREAS
REL = 1e-12
GRAM_POINTS = list(range(2, 15))
CHAIN_POINTS = 10
CHAIN_N = list(range(1, 9))
MIXED_NF = list(range(0, 11))
EXACT_AREA_MAX = 4096
SPECIES = 48


# ---------------------------------------------------------------------------
# Temperley-Lieb link states (at most one through-line) and their action
# ---------------------------------------------------------------------------
def link_states(npts: int, defects: int) -> list:
    """Non-crossing link states on npts points with `defects` unpaired points not enclosed by arcs."""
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
    """S_aa = (-1)^(arcs nested inside the arcs of a + floor(d_a/2)), d_a the through-line position (odd n)."""
    nested = sum((y - x - 1) // 2 for (x, y) in state[0])
    shift = state[1][0] // 2 if state[1] else 0
    return -1 if (nested + shift) % 2 else 1


def gram_matrix(npts: int, delta: float) -> np.ndarray:
    _states, lm = loop_matrix(npts)
    return np.sign(delta) ** lm * abs(delta) ** lm.astype(float)


def inertia(mat) -> dict:
    vals = np.linalg.eigvalsh(0.5 * (mat + mat.T))
    if len(vals) == 0:
        return {"dim": 0, "ghosts": 0, "min_rel_eig": 0.0}
    scale = float(np.max(np.abs(vals)))
    return {"dim": int(len(vals)), "ghosts": int(np.sum(vals < -REL * scale)), "min_rel_eig": float(vals[0] / scale)}


def tl_generator(states, i: int, delta: float) -> np.ndarray:
    """Matrix of e_i (points i, i + 1) on the standard module spanned by `states` (columns = inputs)."""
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
    """[1], [2], ..., [n] at loop value delta: [1] = 1, [2] = delta, [j + 1] = delta [j] - [j - 1]."""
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


# ---------------------------------------------------------------------------
# Sewing tests
# ---------------------------------------------------------------------------
def koszul(n: int) -> int:
    return -1 if (n * (n - 1) // 2) % 2 else 1


def grams_at(delta: float) -> dict:
    rows = []
    koszul_res = 0.0
    for n in GRAM_POINTS:
        states, _lm = loop_matrix(n)
        gb = gram_matrix(n, delta)
        gn = gram_matrix(n, -delta)
        gg = koszul(n) * gn
        svec = np.array([nest_sign(s) for s in states], dtype=float)
        ident = (-1) ** (n // 2) * (svec[:, None] * gb * svec[None, :])
        koszul_res = max(koszul_res, float(np.max(np.abs(gn - ident))))
        rows.append({"points": n, "dim": len(states), "b": inertia(gb), "f_naive": inertia(gn), "f_graded": inertia(gg)})
    return {"rows": rows, "koszul_identity_residual": koszul_res}


def chains_at(delta: float) -> dict:
    states, _lm = loop_matrix(CHAIN_POINTS)
    out = {}
    for name, loop, sign in (("b", delta, 1), ("f_naive", -delta, 1), ("f_graded", -delta, koszul(CHAIN_POINTS))):
        g = sign * gram_matrix(CHAIN_POINTS, loop)
        gens = [tl_generator(states, i, loop) for i in range(CHAIN_POINTS - 1)]
        selfadj = max(float(np.max(np.abs(g @ e - e.T @ g))) for e in gens)
        tl_rel = max(float(np.max(np.abs(e @ e - loop * e))) for e in gens)
        h = sum(np.eye(len(states)) - e / loop for e in gens)
        td = sla.expm(-h)
        worst = 1.0
        for n_chain in CHAIN_N:
            mat = g @ np.linalg.matrix_power(td, n_chain)
            vals = np.linalg.eigvalsh(0.5 * (mat + mat.T))
            worst = min(worst, float(vals[0] / np.max(np.abs(vals))))
        out[name] = {"min_rel_eig": worst, "selfadjoint_err": selfadj, "tl_relation_err": tl_rel}
    return out


def mixed_at(delta: float) -> dict:
    rows = []
    for nf in MIXED_NF:
        npts = 4 + nf
        states, _lm = loop_matrix(npts)
        row = {"n_f": nf, "points": npts}
        for name, loop, sign in (("b", delta, 1), ("f_naive", -delta, 1), ("f_graded", -delta, koszul(nf))):
            proj = jones_wenzl(states, loop)
            idem = float(np.max(np.abs(proj @ proj - proj)))
            form = sign * compressed_form(gram_matrix(npts, loop), proj)
            row[name] = dict(inertia(form), idempotent_err=idem)
        rows.append(row)
    return {"rows": rows}


# ---------------------------------------------------------------------------
# q-6j symbols in log space and spin-1/2 F-blocks (W42-INV2 construction)
# ---------------------------------------------------------------------------
class QSixJ:
    def __init__(self, k):
        self.k = k
        logs = [0.0]
        for n in range(1, k + 3):
            logs.append(math.log(C.qnum(n, k + 2)) if n < k + 2 else -math.inf)
        self.lf = np.cumsum(logs)
        self.lf[k + 2:] = -math.inf
        self.log_qn = logs

    def triad(self, a2, b2, c2) -> bool:
        if (a2 + b2 + c2) % 2 or c2 < abs(a2 - b2) or c2 > a2 + b2:
            return False
        return (a2 + b2 + c2) <= 2 * self.k

    def lfac(self, n: int) -> float:
        if n >= self.k + 2:
            return -math.inf
        return float(self.lf[n])

    def log_delta(self, a2, b2, c2) -> float:
        return 0.5 * (self.lfac((a2 + b2 - c2) // 2) + self.lfac((a2 - b2 + c2) // 2)
                      + self.lfac((-a2 + b2 + c2) // 2) - self.lfac((a2 + b2 + c2) // 2 + 1))

    def sixj(self, a2, b2, e2, c2, d2, f2) -> float:
        tri = [(a2, b2, e2), (a2, d2, f2), (c2, b2, f2), (c2, d2, e2)]
        lpref = sum(self.log_delta(*t) for t in tri)
        sums = [(x + y + z) // 2 for (x, y, z) in tri]
        tops = [(a2 + b2 + c2 + d2) // 2, (a2 + e2 + c2 + f2) // 2, (b2 + e2 + d2 + f2) // 2]
        total = 0.0
        for z in range(max(sums), min(tops) + 1):
            den = sum(self.lfac(z - s) for s in sums) + sum(self.lfac(t - z) for t in tops)
            if not math.isfinite(den):
                raise AssertionError("q-factorial beyond the level in a denominator")
            num = self.lfac(z + 1)
            if num == -math.inf:
                continue
            total += (-1) ** z * math.exp(num - den + lpref)
        return total

    def qn(self, n: int) -> float:
        return math.exp(self.log_qn[n])

    def fblock(self, a2, d2, b2=1, c2=1):
        es = [e for e in range(abs(a2 - b2), a2 + b2 + 1, 2) if self.triad(a2, b2, e) and self.triad(e, c2, d2)]
        fs = [f for f in range(abs(b2 - c2), b2 + c2 + 1, 2) if self.triad(b2, c2, f) and self.triad(a2, f, d2)]
        if not es or not fs:
            return None
        sign = (-1) ** ((a2 + b2 + c2 + d2) // 2)
        return np.array([[sign * math.sqrt(self.qn(e + 1) * self.qn(f + 1)) * self.sixj(a2, b2, e, c2, d2, f)
                          for f in fs] for e in es])


def fblock_orthogonality(k: int) -> dict:
    sj = QSixJ(k)
    worst = 0.0
    count = 0
    for a2 in range(0, k + 1):
        for d2 in (a2 - 2, a2, a2 + 2):
            if d2 < 0 or d2 > k:
                continue
            f = sj.fblock(a2, d2)
            if f is None:
                continue
            if f.shape[0] != f.shape[1]:
                worst = max(worst, 1.0)
                continue
            worst = max(worst, float(np.max(np.abs(f @ f.T - np.eye(f.shape[0])))))
            count += 1
    return {"k": k, "blocks": count, "max_dev": worst}


# ---------------------------------------------------------------------------
# Area: singlet paths, fermion modes, subdivision
# ---------------------------------------------------------------------------
def propagate_log(k: int, steps: int, snaps: set) -> dict:
    length = min(k, steps) + 1
    v = np.zeros(length)
    v[0] = 1.0
    log_scale = 0.0
    out = {}
    for t in range(1, steps + 1):
        nv = np.zeros(length)
        nv[1:] += v[:-1]
        nv[:-1] += v[1:]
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
        new = [0] * (k + 1)
        for x, v in enumerate(vec):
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
def log_verlinde(k: int, n: int):
    th = mp.pi / (k + 2)
    lead = n * mp.log(2 * mp.cos(th))
    tot = mp.mpf(0)
    for l in range(k + 1):
        ang = (l + 1) * th
        tot += (2 / mp.mpf(k + 2)) * mp.sin(ang) ** 2 * (mp.cos(ang) / mp.cos(th)) ** n
    return lead + mp.log(tot)


def fermion_glue(parts: list) -> dict:
    """Exact parity-graded gluing of 48 Weyl modes per cell with one global fermion-parity superselection.

    A region with N cells and fixed parity has 2^(48 N - 1) states; gluing r regions sums over the
    2^(r - 1) parity assignments with even total parity. Exponents are exact integers.
    """
    n = sum(parts)
    direct = SPECIES * n - 1
    graded = (len(parts) - 1) + sum(SPECIES * x - 1 for x in parts)
    ungraded = sum(SPECIES * x - 1 for x in parts)
    return {"direct_log2": direct, "graded_log2": graded, "ungraded_log2": ungraded,
            "graded_dev_nats": abs(graded - direct) * math.log(2.0),
            "ungraded_dev_nats": abs(ungraded - direct) * math.log(2.0)}


def area_row(area: int, log_dim_phys: float) -> dict:
    k = C.level_primary(area)
    n = C.n_cell_of_area(area)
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
    st = propagate_log(k, n, snaps)
    direct = st[n][1] + math.log(float(st[n][0][0]))
    devs = {}
    ferm = {}
    for name, parts in sp:
        if len(parts) == 2:
            glued = log_dot(st[parts[0]], st[parts[1]])
            devs[name] = abs(glued - direct)
        else:
            a, b, c = parts
            left = log_dot(st[a + b], st[c])
            right = log_dot(st[a], st[b + c])
            devs[name] = max(abs(left - direct), abs(right - direct), abs(left - right))
        ferm[name] = fermion_glue(parts)
    verl = float(log_verlinde(k, n))
    fermion_term = SPECIES * n * math.log(2.0) - math.log(2.0)
    row = {"area": area, "k": k, "N_cell": n, "log_paths_float": direct, "log_paths_verlinde": verl,
           "float_vs_verlinde": abs(direct - verl), "corner_subdivision_dev": devs, "fermion_glue": ferm,
           "fermion_term": fermion_term, "log_dim_physical_gg": log_dim_phys,
           "S_tot": verl + fermion_term + log_dim_phys}
    if area <= EXACT_AREA_MAX:
        ex = exact_counts(k, n, snaps)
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


def main() -> dict:
    out: dict = {"stage": "s2_b1_sewing_area"}
    s1 = C.read_json(C.RESULTS / "s1_b1_hopf.json")
    log_dims = {r["area"]: r["physical_gg"]["log_dim"] for r in s1["rows"]}
    sew = []
    for area in AREAS:
        k = C.level_primary(area)
        delta = C.qnum(2, k + 2)
        g = grams_at(delta)
        ch = chains_at(delta)
        mx = mixed_at(delta)
        fb = fblock_orthogonality(k)
        sew.append({
            "area": area, "k": k, "delta": delta, "grams": g["rows"], "koszul_identity_residual": g["koszul_identity_residual"],
            "chains": ch, "mixed": mx["rows"], "fblocks": fb,
            "ghosts": {form: sum(r[form]["ghosts"] for r in g["rows"]) for form in ("b", "f_naive", "f_graded")},
            "mixed_ghosts": {form: sum(r[form]["ghosts"] for r in mx["rows"]) for form in ("b", "f_naive", "f_graded")},
        })
    out["sewing"] = sew
    graded_total = sum(r["ghosts"]["f_graded"] for r in sew)
    mixed_graded_total = sum(r["mixed_ghosts"]["f_graded"] for r in sew)
    chain_min = min(r["chains"]["f_graded"]["min_rel_eig"] for r in sew)
    gram_min_graded = min(min(x["f_graded"]["min_rel_eig"] for x in r["grams"]) for r in sew)
    f_dev = max(r["fblocks"]["max_dev"] for r in sew)
    kos = max(r["koszul_identity_residual"] for r in sew)
    rows = [area_row(a, log_dims[a]) for a in AREAS]
    out["area"] = rows
    a9, a10 = AREAS[-2], AREAS[-1]
    s_tot = [r["S_tot"] for r in rows]
    alpha = (math.log(s_tot[-1]) - math.log(s_tot[-2])) / (math.log(a10) - math.log(a9))
    corner = [r["log_paths_verlinde"] for r in rows]
    alpha_corner = (math.log(corner[-1]) - math.log(corner[-2])) / (math.log(a10) - math.log(a9))
    alpha_series = [(math.log(s_tot[i + 1]) - math.log(s_tot[i])) / (math.log(AREAS[i + 1]) - math.log(AREAS[i]))
                    for i in range(len(AREAS) - 1)]
    sub_corner = max(max(r["corner_subdivision_dev"].values()) for r in rows)
    sub_fermion = max(max(v["graded_dev_nats"] for v in r["fermion_glue"].values()) for r in rows)
    out["alpha_local_top"] = alpha
    out["alpha_local_series"] = alpha_series
    out["corner_only_alpha_local_top"] = alpha_corner
    out["S_tot"] = s_tot
    out["S_tot_per_area"] = [s / a for s, a in zip(s_tot, AREAS)]
    out["subdivision"] = {"corner_max_dev_nats": sub_corner, "fermion_graded_max_dev_nats": sub_fermion,
                          "fermion_ungraded_max_dev_nats": max(max(v["ungraded_dev_nats"] for v in r["fermion_glue"].values())
                                                               for r in rows)}
    out["float_vs_verlinde_max"] = max(r["float_vs_verlinde"] for r in rows)
    out["gate_fields"] = {
        "graded_ghosts_total": int(graded_total),
        "graded_chain_min_rel_eig": min(chain_min, gram_min_graded),
        "mixed_graded_ghosts_total": int(mixed_graded_total),
        "f_orth_max_dev": f_dev,
        "koszul_identity_residual_max": kos,
        "alpha_local_top": alpha,
        "subdivision_max_dev_nats": max(sub_corner, sub_fermion),
    }
    out["diagnostics"] = {
        "naive_ghosts_per_area": [r["ghosts"]["f_naive"] for r in sew],
        "bosonic_ghosts_per_area": [r["ghosts"]["b"] for r in sew],
        "mixed_naive_ghosts_per_area": [r["mixed_ghosts"]["f_naive"] for r in sew],
        "mixed_bosonic_ghosts_per_area": [r["mixed_ghosts"]["b"] for r in sew],
        "naive_chain_min_rel_eig": min(r["chains"]["f_naive"]["min_rel_eig"] for r in sew),
        "bosonic_chain_min_rel_eig": min(r["chains"]["b"]["min_rel_eig"] for r in sew),
        "tl_selfadjoint_max": max(max(c["selfadjoint_err"] for c in r["chains"].values()) for r in sew),
        "tl_relation_max": max(max(c["tl_relation_err"] for c in r["chains"].values()) for r in sew),
        "jw_idempotent_max": max(max(x[f]["idempotent_err"] for f in ("b", "f_naive", "f_graded")) for r in sew
                                 for x in r["mixed"]),
        "mixed_dims": {str(x["n_f"]): x["b"]["dim"] for x in sew[-1]["mixed"]},
    }
    C.write_json(C.RESULTS / "s2_b1_sewing_area.json", out)
    C.record_decision("S2", "Fermi statistics of the edge fermions carried by the Koszul grading of the pairing",
                      "the twisted loop value -[2]_q gives (-1)^loops = (-1)^floor(n/2) S_a S_b; the Koszul sign of "
                      "reversing n odd points is (-1)^(n(n-1)/2), which has the same parity, so the graded pairing is "
                      "congruent to the bosonic Gram while the ungraded one is not",
                      f"graded ghosts={graded_total}; naive ghosts per area={sew[0]['ghosts']['f_naive']}; "
                      f"identity residual={kos:.1e}")
    C.record_decision("S2", "mixed graviton + fermion sewing compresses the Gram to the Jones-Wenzl P_4 image",
                      "one spin-2 puncture is four spin-1/2 strands symmetrized by P_4; the compressed form is the "
                      "restriction of the Gram (G-self-adjoint idempotent) to the spin-2 sector",
                      f"mixed graded ghosts={mixed_graded_total}")
    C.record_decision("S2", "area term includes one mode per Weyl species per cell and one global parity superselection",
                      "48 N_cell log 2 - log 2 glues exactly under parity-graded concatenation (2^(r-1) parity "
                      "assignments for r regions); the corner path count glues by path concatenation",
                      f"alpha_loc={alpha:.6f}; corner-only alpha={alpha_corner:.6f}; subdivision corner={sub_corner:.2e}, "
                      f"fermion={sub_fermion:.1e}")
    return out


if __name__ == "__main__":
    res = main()
    print("gate", res["gate_fields"])
    print("diag", res["diagnostics"])
    print("alpha series", [round(a, 5) for a in res["alpha_local_series"]], "corner", res["corner_only_alpha_local_top"])
    print("subdivision", res["subdivision"], "float vs verlinde", res["float_vs_verlinde_max"])
    print("exact", [(r["area"], r.get("exact_integer_glue_max_abs_diff"), r.get("exact_log_vs_float")) for r in res["area"]])
    print("mixed top", [(x["n_f"], x["b"]["dim"], x["b"]["ghosts"], x["f_naive"]["ghosts"], x["f_graded"]["ghosts"])
                        for x in res["sewing"][-1]["mixed"]])
    print("grams top", [(x["points"], x["b"]["ghosts"], x["f_naive"]["ghosts"], x["f_graded"]["ghosts"])
                        for x in res["sewing"][-1]["grams"]])
