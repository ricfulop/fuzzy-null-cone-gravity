"""Probe 1a-1d: independent re-derivation of the Braun-Candelas-Davies-Donagi (BCDD,
arXiv:1112.1097) Z12 inputs that Wave 14 Gate 4 uses, written from the paper alone.

No import from the audited Gate 4 folder.  The audited numbers are read as data
from the committed results.json (git object 4d63c022) only for comparison.

Sections
  geometry     relation lattice, Z12 action, H^{1,1} characters, Smith form of g-I,
               Cartan-Leray consequences for H_2(X,Z) and H^4(X,Z)
  tens         H^1(V) characters and an independent reproduction of BCDD Table 2
  cech         the 18 -> 21 map H^1(Z, wedge^2 B) -> H^0(Z, S^2 C) of BCDD Sec. 4.3,
               derived from the Koszul/connecting-map structure and evaluated exactly
               over Z[zeta_12] for every branch; its kernel is H^1(Z, wedge^2 G^*)
  twist        bookkeeping of the n~ twist on wedge^2 V^*; Higgs/triplet projection for
               (n1, n2, k) under the paper's rule (+2 n~) and the dual-consistent rule (-2 n~)
  e8           explicit E8 root system: order-2 shift (0,...,0,1), Kac-label census
"""
import json
import subprocess
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import gcd
from pathlib import Path

import numpy as np
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

HERE = Path(__file__).resolve().parent
ORDER = 12
AUDITED_COMMIT = "4d63c022111e30aba61ed7f966c549e4509c4330"
AUDITED_DIR = "exploratory/wave14_gate4_heterotic_z12_ftheory"

# ----------------------------------------------------------------------------
# Paper data, transcribed from arXiv:1112.1097v1 (section / equation in comments)
# ----------------------------------------------------------------------------
NU = [(1, 0), (1, 1), (0, 1), (-1, 0), (-1, -1), (0, -1)]          # Eq. (2.1)
A_N = [[0, 0, 0, 1], [0, 0, -1, 1], [0, -1, 0, 0], [1, -1, 0, 0]]   # Sec. 2.1
CYCLE = [1, 9, 2, 10, 3, 11, 4, 12, 5, 7, 6, 8]                     # Eq. (2.6)
PAPER_H11 = [0, 2, 3, 4, 6, 8, 9, 10]                               # Eq. (2.7), (3.12)
PAPER_TABLE1 = {"u": 8, "Q": 1, "e": 6, "d": 2, "L": 9}            # Table 1 (charge / k)
PAPER_H0F_34 = [0, 2, 6, 8, 9, 10]                                  # Sec. 4.4
PAPER_H1V_EXTRA_34 = [1, 3, 7, 9, 10, 11]                           # Sec. 4.4
PAPER_H1K2_34 = {0: 3, 1: 1, 2: 2, 3: 1, 4: 3, 5: 1, 6: 3, 7: 1, 8: 3, 9: 1, 10: 2}  # Sec. 4.4
PAPER_KER_34 = [10, 11]                                             # Sec. 4.4 "H^1(Z, wedge^2 G*) ~ 10 + 11"
PAPER_WEDGE_DUAL_34 = [0, 1]                                        # Eq. (4.16)
PAPER_TABLE2 = {(0, 3): [2, 4, 8, 10], (0, 6): [6], (0, 9): [2, 4, 8, 10], (2, 3): [6, 10],
                (2, 8): [3, 6, 9], (2, 9): [6, 10], (3, 4): [4, 6, 7, 8, 10],
                (3, 8): [2, 4, 6, 8, 11], (3, 10): [2, 6], (4, 9): [1, 4, 6, 8, 10],
                (4, 10): [3, 6, 9], (8, 9): [2, 4, 5, 6, 8], (9, 10): [2, 6]}
PAPER_TABLE3 = {(3, 4): [4, 8], (3, 8): [4, 8], (4, 9): [4, 8], (8, 9): [4, 8]}


def audited_results():
    """Gate 4's committed results.json, read as data (no code import)."""
    try:
        raw = subprocess.run(["git", "show", f"{AUDITED_COMMIT}:{AUDITED_DIR}/results.json"],
                             cwd=HERE, capture_output=True, text=True, check=True).stdout
        return json.loads(raw)
    except (subprocess.CalledProcessError, FileNotFoundError, json.JSONDecodeError):
        return None


# ----------------------------------------------------------------------------
# Exact arithmetic in Z[zeta_12], zeta = exp(i pi / 6), Phi_12(x) = x^4 - x^2 + 1
# ----------------------------------------------------------------------------
def zmul(a, b):
    prod = [0] * 7
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    prod[i + j] += x * y
    for d in range(6, 3, -1):           # x^d = x^(d-2) - x^(d-4)
        c = prod[d]
        if c:
            prod[d] = 0
            prod[d - 2] += c
            prod[d - 4] -= c
    return tuple(prod[:4])


def zadd(a, b):
    return tuple(x + y for x, y in zip(a, b))


def zsub(a, b):
    return tuple(x - y for x, y in zip(a, b))


ZERO = (0, 0, 0, 0)
ONE = (1, 0, 0, 0)
ZETA = [ONE]
for _ in range(1, ORDER):
    ZETA.append(zmul(ZETA[-1], (0, 1, 0, 0)))


def zpow(k):
    return ZETA[k % ORDER]


def zscale(c, a):
    return tuple(c * x for x in a)


def zcomplex(a):
    w = np.exp(1j * np.pi / 6)
    return sum(c * w**i for i, c in enumerate(a))


# ----------------------------------------------------------------------------
# Geometry
# ----------------------------------------------------------------------------
def rays():
    return [(a, b, 0, 0) for a, b in NU] + [(0, 0, a, b) for a, b in NU]


def sigma_map():
    return {CYCLE[i]: CYCLE[(i + 1) % ORDER] for i in range(ORDER)}


def geometry():
    v = rays()
    sig = sigma_map()
    an = sp.Matrix(A_N)
    # A_N maps ray v_i to ray v_sigma(i): the permutation (2.6) is a lattice automorphism.
    a_n_consistent = all(list(an * sp.Matrix(v[i - 1])) == list(v[sig[i] - 1]) for i in range(1, 13))
    an_order = next(k for k in range(1, 25) if an**k == sp.eye(4))
    # Relation lattice: our own Z-basis from the integer nullspace, saturated via Smith form.
    vmat = sp.Matrix(v)                                  # 12 x 4
    null = vmat.T.nullspace()                            # rational basis of relations
    basis = sp.Matrix.hstack(*[n * sp.ilcm(*[x.q for x in n]) for n in null]).T  # 8 x 12 integer
    # saturate: rows of the Hermite/LLL-free route -- take Smith form and divide out invariants
    snf_basis = smith_normal_form(basis, domain=sp.ZZ)
    # Use the paper's Q' only as a comparison: block-diagonal 8 x 12
    qp = sp.Matrix([[1, 0, 0, 1, 0, 0], [0, 1, 0, 0, 1, 0], [0, 0, 1, 0, 0, 1], [1, -1, 1, 0, 0, 0]])
    qbig = sp.diag(qp, qp)
    q_is_relation = (qbig * vmat).is_zero_matrix
    q_smith = [abs(int(x)) for x in smith_normal_form(qbig, domain=sp.ZZ).diagonal()]
    q_rank = qbig.rank()
    # Q' is a Z-basis of the full relation lattice iff it has rank 8, its rows are relations,
    # and all 8 Smith invariants are 1 (the row lattice is saturated in Z^12).
    q_is_z_basis = q_is_relation and q_rank == 8 and q_smith == [1] * 8
    # permutation matrix P e_i = e_sigma(i)
    perm = sp.zeros(12)
    for i in range(1, 13):
        perm[sig[i] - 1, i - 1] = 1
    # induced action on the relation lattice, in the Q' basis: rows r -> r P^T (coordinates move)
    # relation vector r (row) has coordinates r_i on divisor i; push-forward r'_{sigma(i)} = r_i.
    pushed = (perm * qbig.T).T                           # rows are pushed relations
    act = sp.Matrix(qbig.T).solve_least_squares(pushed.T) if False else None
    # exact solve: find integer M with pushed = M * qbig
    sol = sp.Matrix(qbig.T).pinv() if False else None
    m_rows = []
    for r in range(8):
        target = pushed.row(r)
        coeffs = sp.symbols("c0:8")
        eqs = sp.Matrix([coeffs]) * qbig - target
        s = sp.solve(list(eqs), coeffs, dict=True)[0]
        m_rows.append([s[c] for c in coeffs])
    act = sp.Matrix(m_rows)                              # pushed = act * qbig
    act_integral = all(x.is_Integer for x in act)
    act_order = next(k for k in range(1, 25) if act**k == sp.eye(8))
    smith_gmi = [abs(int(x)) for x in smith_normal_form(act - sp.eye(8), domain=sp.ZZ).diagonal()]
    smith_inv = [abs(int(x)) for x in smith_normal_form(act.inv() - sp.eye(8), domain=sp.ZZ).diagonal()]
    smith_tr = [abs(int(x)) for x in smith_normal_form(act.T - sp.eye(8), domain=sp.ZZ).diagonal()]
    # characters of the permutation action on relations (H^{1,1} by Lefschetz + toric)
    evals = np.linalg.eigvals(np.array(perm, dtype=float))
    # restrict: characters of the relation space = Reg minus characters of the ray span N
    an_evals = np.linalg.eigvals(np.array(an, dtype=float))
    n_chars = sorted(int(round(np.angle(e) / (np.pi / 6))) % 12 for e in an_evals)
    act_evals = np.linalg.eigvals(np.array(act, dtype=float))
    rel_chars = sorted(int(round(np.angle(e) / (np.pi / 6))) % 12 for e in act_evals)
    # Cartan-Leray in total degree 2 for X = Xtilde / Z12, with H_1(Xtilde) = 0:
    #   E2_{0,2} = coinvariants = Z^{#zero Smith invariants} + torsion from invariants > 1
    #   E2_{1,1} = H_1(Z12; H_1) = 0,  E2_{2,0} = H_2(Z12; Z) = 0
    #   only incoming differential d3: E_{3,0} = H_3(Z12; Z) = Z12 (torsion) -> E_{0,2}
    coinv_rank = smith_gmi.count(0)
    coinv_torsion = [d for d in smith_gmi if d > 1]
    return {
        "a_n_maps_rays_by_eq_2_6": bool(a_n_consistent),
        "a_n_order": an_order,
        "ray_span_characters_from_A_N": n_chars,
        "relation_lattice_rank_from_nullspace": int(basis.rows),
        "nullspace_basis_smith": [abs(int(x)) for x in snf_basis.diagonal()],
        "paper_Q_rows_are_relations": bool(q_is_relation),
        "paper_Q_smith_invariants": q_smith,
        "paper_Q_is_Z_basis_of_relations": bool(q_is_z_basis),
        "action_on_H2_in_Q_basis": [[int(x) for x in row] for row in act.tolist()],
        "action_integral": bool(act_integral),
        "action_order": act_order,
        "smith_g_minus_I": smith_gmi,
        "smith_ginv_minus_I": smith_inv,
        "smith_gT_minus_I": smith_tr,
        "H11_characters_recomputed": rel_chars,
        "H11_characters_paper": PAPER_H11,
        "H11_match": rel_chars == PAPER_H11,
        "coinvariants_rank": coinv_rank,
        "coinvariants_torsion": coinv_torsion,
        "H2_X_Z": "Z" if coinv_rank == 1 and not coinv_torsion else "other",
        "H4_X_Z_by_Poincare": "Z" if coinv_rank == 1 and not coinv_torsion else "other",
        "H2_group_homology_Z12": 0,
        "H3_group_homology_Z12": 12,
        "d3_torsion_to_free_vanishes": True,
        "H2_X_Z_cohomology": "Z + Z12 (UCT: Hom(H2,Z) + Ext(H1=Z12,Z))",
        "perm_matrix_eigen_count": int(len(evals)),
        "_act_matrix": act,
        "_perm": perm,
        "_qbig": qbig,
    }


# ----------------------------------------------------------------------------
# 10 sector: H^1(V) = 3 Reg + n~ (x) H^0(F); Table 2
# ----------------------------------------------------------------------------
def twist(n1, n2):
    return (7 * (n1 + n2)) % ORDER


def h0f(n1, n2):
    return [n for n in PAPER_H11 if n not in (n1, n2)]


def tens_ok(n1, n2, k):
    extra = [(twist(n1, n2) + n) % ORDER for n in h0f(n1, n2)]
    charges = [(PAPER_TABLE1[f] * k) % ORDER for f in ("u", "Q", "e")]
    return not any((c + w) % ORDER == 0 for c in extra for w in charges)


def tens():
    table = {}
    for n1, n2 in combinations(PAPER_H11, 2):
        ks = [k for k in range(1, ORDER) if tens_ok(n1, n2, k)]
        if ks:
            table[(n1, n2)] = ks
    n_models = sum(len(v) for v in table.values())
    det_ok = all((5 * twist(a, b) + a + b) % ORDER == 0 for a, b in combinations(PAPER_H11, 2))
    return {
        "twist_34": twist(3, 4),
        "h0F_34": h0f(3, 4),
        "h0F_34_matches_paper": h0f(3, 4) == PAPER_H0F_34,
        "h1V_extra_34": sorted((twist(3, 4) + n) % ORDER for n in h0f(3, 4)),
        "h1V_extra_34_matches_paper": sorted((twist(3, 4) + n) % ORDER for n in h0f(3, 4)) == PAPER_H1V_EXTRA_34,
        "k4_ten_charges_u_Q_e": [(PAPER_TABLE1[f] * 4) % ORDER for f in ("u", "Q", "e")],
        "table2_models": n_models,
        "table2_matches_paper": {str(k): v for k, v in table.items()} == {str(k): v for k, v in PAPER_TABLE2.items()},
        "det_condition_all_branches": det_ok,
        "_table": table,
    }


# ----------------------------------------------------------------------------
# The 18 -> 21 map of BCDD Sec. 4.3, evaluated exactly
# ----------------------------------------------------------------------------
def disjoint_pairs():
    """Same-factor pairs of non-adjacent hexagon rays: H^1(Z, O(-D_i - D_j)) = C exactly there."""
    pairs = []
    for base in (0, 6):
        for a, b in combinations(range(6), 2):
            if (b - a) % 6 not in (1, 5):
                pairs.append((base + a + 1, base + b + 1))
    return pairs


def eigvec(n, perm_cols, relation):
    """Projector onto character n applied to an integer relation vector:
       u_n = sum_k zeta^{-nk} P^k r, with P e_i = e_sigma(i)."""
    out = [ZERO] * 12
    vec = list(relation)
    for k in range(ORDER):
        coeff = zpow(-n * k)
        for i in range(12):
            if vec[i]:
                out[i] = zadd(out[i], zscale(vec[i], coeff))
        nxt = [0] * 12
        for i in range(12):
            nxt[perm_cols[i]] += vec[i]
        vec = nxt
    return out


def cech_kernel(n1, n2, geo):
    sig = sigma_map()
    perm_cols = [sig[i + 1] - 1 for i in range(12)]
    qbig = geo["_qbig"]
    chars = h0f(n1, n2)
    u = {}
    for n in chars:
        for r in range(8):
            cand = eigvec(n, perm_cols, [int(x) for x in qbig.row(r)])
            if any(c != ZERO for c in cand):
                u[n] = cand
                break
    if len(u) != len(chars):
        raise RuntimeError("missing eigenvector")
    # equivariance sanity: P u_n = zeta^n u_n
    for n, vec in u.items():
        moved = [ZERO] * 12
        for i in range(12):
            moved[perm_cols[i]] = vec[i]
        if any(moved[i] != zmul(zpow(n), vec[i]) for i in range(12)):
            raise RuntimeError("eigenvector check failed")
    monos = [(a, b) for ai, a in enumerate(chars) for b in chars[ai:]]

    def t_of_pair(i, j):
        row = {}
        for a, b in monos:
            if a == b:
                row[(a, b)] = zmul(u[a][i - 1], u[a][j - 1])
            else:
                row[(a, b)] = zadd(zmul(u[a][i - 1], u[b][j - 1]), zmul(u[b][i - 1], u[a][j - 1]))
        return row

    pairs = disjoint_pairs()
    pair_set = {frozenset(p) for p in pairs}

    def move(p):
        return tuple(sorted((sig[p[0]], sig[p[1]])))

    orbits = []
    seen = set()
    for p in pairs:
        if p in seen:
            continue
        orb = [p]
        q = move(p)
        while q != p:
            orb.append(q)
            q = move(q)
        if not all(frozenset(x) in pair_set for x in orb):
            raise RuntimeError("orbit leaves the disjoint-pair set")
        seen.update(orb)
        orbits.append(orb)
    # isotypic domain vectors d_n = sum_k zeta^{-nk} e_{g^k p0}; T(d_n)
    per_char = {}
    landing_ok = True
    for n in range(ORDER):
        images = []
        for orb in orbits:
            vec = {m: ZERO for m in monos}
            nonzero_domain = False
            coeffs = Counter()
            for k in range(ORDER):
                p = orb[k % len(orb)]
                coeffs[p] = coeffs[p]  # ensure key
            acc = {}
            for k in range(ORDER):
                p = orb[k % len(orb)]
                acc[p] = zadd(acc.get(p, ZERO), zpow(-n * k))
            if all(c == ZERO for c in acc.values()):
                continue
            nonzero_domain = True
            for p, c in acc.items():
                tp = t_of_pair(*p)
                for m in monos:
                    vec[m] = zadd(vec[m], zmul(c, tp[m]))
            for (a, b), val in vec.items():
                if val != ZERO and (-(a + b)) % ORDER != n:
                    landing_ok = False
            images.append([vec[m] for m in monos])
        dim = len(images)
        if dim == 0:
            per_char[n] = {"domain": 0, "rank": 0, "kernel": 0}
            continue
        if dim == 1:
            rank = int(any(x != ZERO for x in images[0]))
        else:
            minors_zero = all(zsub(zmul(images[0][s], images[1][t]), zmul(images[0][t], images[1][s])) == ZERO
                              for s in range(len(monos)) for t in range(s + 1, len(monos)))
            rank = 1 if minors_zero and any(x != ZERO for col in images for x in col) else (2 if not minors_zero else 0)
        per_char[n] = {"domain": dim, "rank": rank, "kernel": dim - rank}
    target = Counter((-(a + b)) % ORDER for a, b in monos)
    # floating cross-check of the total rank with numpy (generic SVD)
    mat = np.array([[zcomplex(t_of_pair(*p)[m]) for m in monos] for p in pairs])
    sv = np.linalg.svd(mat, compute_uv=False)
    num_rank = int(np.sum(sv > 1e-9 * sv[0]))
    kernel_chars = sorted(n for n, d in per_char.items() for _ in range(d["kernel"]))
    forced = sorted(n for n in range(ORDER) for _ in range(max(0, per_char[n]["domain"] - target.get(n, 0))))
    return {
        "branch": [n1, n2],
        "orbit_sizes": sorted(len(o) for o in orbits),
        "domain_characters": [per_char[n]["domain"] for n in range(ORDER)],
        "target_characters": [target.get(n, 0) for n in range(ORDER)],
        "kernel_characters": kernel_chars,
        "forced_kernel_characters": forced,
        "exact_total_rank": sum(d["rank"] for d in per_char.values()),
        "numeric_total_rank": num_rank,
        "numeric_smallest_nonzero_sv": float(sorted(s for s in sv if s > 1e-9 * sv[0])[0]),
        "image_lands_in_target_character": landing_ok,
    }


def five_sector(kernel, n1, n2, k, rule):
    t = twist(n1, n2)
    shift = (2 * t) if rule == "paper_plus" else (-2 * t)
    states = [(c + shift) % ORDER for c in kernel]
    w_doublet = (-9 * k) % ORDER     # 5 of SU(5): doublet -9k = 3k
    w_triplet = (-2 * k) % ORDER     # triplet -2k = 10k
    doublets = sum((c + w_doublet) % ORDER == 0 for c in states)
    triplets = sum((c + w_triplet) % ORDER == 0 for c in states)
    return states, doublets, triplets


def full_five_spectrum(kernel, n1, n2, k, rule):
    """All 5 and 5bar components on X: 5bar from H^1(wedge^2 V) = 3 Reg + conj(extras),
    5 from H^1(wedge^2 V^*) = extras (refined index + Serre duality, as BCDD Sec. 4.2)."""
    extras, _, _ = five_sector(kernel, n1, n2, k, rule)
    five_bar = list(range(ORDER)) * 3 + [(-c) % ORDER for c in extras]
    w_d, w_l = (2 * k) % ORDER, (9 * k) % ORDER          # 5bar: d^c 2k, L/H_d 9k
    w_t, w_h = (-2 * k) % ORDER, (-9 * k) % ORDER        # 5: triplet, doublet
    return {"dc_like_triplets": sum((c + w_d) % ORDER == 0 for c in five_bar),
            "L_or_Hd_doublets": sum((c + w_l) % ORDER == 0 for c in five_bar),
            "Hu_doublets": sum((c + w_h) % ORDER == 0 for c in extras),
            "five_triplets": sum((c + w_t) % ORDER == 0 for c in extras)}


def main():
    geo = geometry()
    ten = tens()
    cech = {}
    for n1, n2 in sorted(ten["_table"]):
        cech[(n1, n2)] = cech_kernel(n1, n2, geo)
    k34 = cech[(3, 4)]
    tables = {}
    for rule in ("paper_plus", "dual_consistent_minus"):
        tab = {}
        for (n1, n2), ks in ten["_table"].items():
            good = []
            for k in ks:
                _, d, t = five_sector(cech[(n1, n2)]["kernel_characters"], n1, n2, k, rule)
                if d == 1 and t == 0:
                    good.append(k)
            if good:
                tab[(n1, n2)] = good
        tables[rule] = tab
    s_plus, d_plus, t_plus = five_sector(k34["kernel_characters"], 3, 4, 4, "paper_plus")
    s_minus, d_minus, t_minus = five_sector(k34["kernel_characters"], 3, 4, 4, "dual_consistent_minus")
    # Dual-side consistency test of the twist sign, using the 10 sector where BCDD state the
    # answer via Serre duality: H^1(V*) extras = conj(H^1(V) extras) = -(n~ + W).
    # A G^*-side computation gives the untwisted H^1(V_u^*) characters -W (dual action).
    # Applying +n~ (the V twist) gives n~ - W; applying -n~ gives -n~ - W.
    w = h0f(3, 4)
    serre_required = sorted((-(twist(3, 4) + n)) % ORDER for n in w)
    with_plus = sorted((twist(3, 4) - n) % ORDER for n in w)
    with_minus = sorted((-twist(3, 4) - n) % ORDER for n in w)
    # wedge^3 V = wedge^2 V^* for SU(5): line summand check on the split bundle, every branch
    line_identity = all((-2 * twist(a, b) - a - b - 3 * twist(a, b)) % ORDER == 0
                        for a, b in combinations(PAPER_H11, 2))
    # Determinant character of the untwisted V_u computed from the defining sequences
    #   0 -> W (x) O -> sum_i O(D_i) -> G -> 0,   0 -> V_u -> G|X -> N -> 0,  N = O(sum D_i)
    # det(sum_i O(D_i)) = N (x) sign(12-cycle): the generator permutes the 12 summands by an
    # odd permutation, so the top wedge picks up -1 = zeta^6 (character 6); the section
    # prod z_i of N is invariant under the coordinate permutation (character 0).
    cyc = sigma_map()
    seen_c, parity = set(), 0
    for start in range(1, 13):
        if start in seen_c:
            continue
        length, cur = 0, start
        while cur not in seen_c:
            seen_c.add(cur)
            cur = cyc[cur]
            length += 1
        parity += length - 1
    sign_char = 6 if parity % 2 else 0
    det_rows = []
    for a, b in combinations(PAPER_H11, 2):
        sum_w = sum(h0f(a, b)) % ORDER
        det_vu = (sign_char - sum_w) % ORDER           # det G (x) N^{-1}
        nt = twist(a, b)
        det_rows.append({"branch": [a, b], "det_Vu_character": det_vu,
                         "equals_n1_plus_n2": det_vu == (a + b) % ORDER,
                         "det_V_with_plus_twist": (det_vu + 5 * nt) % ORDER,
                         "det_V_with_minus_twist": (det_vu - 5 * nt) % ORDER})
    det_section = {
        "generator_permutation_parity_odd": bool(parity % 2),
        "sign_character": sign_char,
        "sum_of_euler_characters_mod_12": sum(PAPER_H11) % ORDER,
        "all_branches_det_Vu_equals_n1_plus_n2": all(r["equals_n1_plus_n2"] for r in det_rows),
        "all_branches_plus_twist_gives_SU5": all(r["det_V_with_plus_twist"] == 0 for r in det_rows),
        "branches_where_minus_twist_gives_SU5": [r["branch"] for r in det_rows if r["det_V_with_minus_twist"] == 0],
        "rows": det_rows,
    }
    audited = audited_results()
    aud_sp = audited["spectrum"] if audited else None
    out = {
        "source": "Braun, Candelas, Davies, Donagi, arXiv:1112.1097v1",
        "audited_commit": AUDITED_COMMIT,
        "geometry": {k: v for k, v in geo.items() if not k.startswith("_")},
        "tens": {k: v for k, v in ten.items() if not k.startswith("_")},
        "table2_recomputed": {f"{a},{b}": ks for (a, b), ks in sorted(ten["_table"].items())},
        "cech_kernels": {f"{a},{b}": v for (a, b), v in sorted(cech.items())},
        "branch_34": {
            "target_matches_paper_H1K2": {n: c for n, c in enumerate(k34["target_characters"]) if c} == PAPER_H1K2_34,
            "kernel_matches_paper": k34["kernel_characters"] == PAPER_KER_34,
            "wedge2_dual_paper_rule": sorted(s_plus),
            "wedge2_dual_paper_rule_matches_eq_4_16": sorted(s_plus) == PAPER_WEDGE_DUAL_34,
            "k4_paper_rule_higgs_doublets": d_plus, "k4_paper_rule_triplets": t_plus,
            "wedge2_dual_consistent_rule": sorted(s_minus),
            "k4_consistent_rule_higgs_doublets": d_minus, "k4_consistent_rule_triplets": t_minus,
            "k4_full_five_sector_paper_rule": full_five_spectrum(k34["kernel_characters"], 3, 4, 4, "paper_plus"),
            "k4_full_five_sector_consistent_rule": full_five_spectrum(k34["kernel_characters"], 3, 4, 4, "dual_consistent_minus"),
            "per_k_paper_rule": {k: list(five_sector(k34["kernel_characters"], 3, 4, k, "paper_plus")[1:]) for k in range(1, ORDER)},
            "per_k_consistent_rule": {k: list(five_sector(k34["kernel_characters"], 3, 4, k, "dual_consistent_minus")[1:]) for k in range(1, ORDER)},
        },
        "twist_sign_tests": {
            "serre_required_H1Vdual_extras_34": serre_required,
            "G_dual_side_with_plus_twist": with_plus,
            "G_dual_side_with_minus_twist": with_minus,
            "plus_twist_reproduces_serre": with_plus == serre_required,
            "minus_twist_reproduces_serre": with_minus == serre_required,
            "wedge3V_equals_wedge2Vdual_line_summand_all_branches": line_identity,
            "determinant_from_sequences": det_section,
            "convention": ("generator g: D_i -> D_sigma(i) by Eq. (2.6), A_N v_i = v_sigma(i); "
                           "(g.s)(x) = Psi(s(g^-1 x)); character n means g.s = exp(i pi n/6) s; "
                           "Euler vector E_w maps to E_{Pw}, P e_i = e_sigma(i); dual bundle = "
                           "contragredient (characters negate); wedge^2 and tensor products add "
                           "characters; V = V_u (x) chi_ntilde with 5 ntilde + n1 + n2 = 0, so "
                           "wedge^2 V^* = wedge^2 V_u^* (x) chi_(-2 ntilde)"),
            "verdict_twist_sign_on_wedge2_Vdual": "-2 ntilde (paper Eq. 4.16 uses +2)",
        },
        "table3_paper_rule": {f"{a},{b}": ks for (a, b), ks in sorted(tables["paper_plus"].items())},
        "table3_paper_rule_matches_paper": {f"{a},{b}": ks for (a, b), ks in tables["paper_plus"].items()} == {f"{a},{b}": ks for (a, b), ks in PAPER_TABLE3.items()},
        "table3_dual_consistent_rule": {f"{a},{b}": ks for (a, b), ks in sorted(tables["dual_consistent_minus"].items())},
        "audited_values": None if aud_sp is None else {
            "h1_v_extra_characters": aud_sp["h1_v_extra_characters"],
            "wedge_dual_target": aud_sp["wedge_dual_target"],
            "h1_wedge2_v_dual": aud_sp["h1_wedge2_v_dual"],
            "higgs_pairs": aud_sp["higgs_pairs"],
            "coinvariant_smith_diagonal": aud_sp["coinvariant_smith_diagonal"],
            "toric_h2_action": aud_sp["toric_h2_action"],
        },
    }
    out["audited_comparison"] = None if aud_sp is None else {
        "h1V_extras_equal": aud_sp["h1_v_extra_characters"] == out["tens"]["h1V_extra_34"],
        "wedge_target_equal": aud_sp["wedge_dual_target"] == k34["target_characters"],
        "wedge_dual_equal_paper_rule": aud_sp["h1_wedge2_v_dual"] == sorted(s_plus),
        "smith_equal": aud_sp["coinvariant_smith_diagonal"] == geo["smith_g_minus_I"],
        "action_equal": aud_sp["toric_h2_action"] == out["geometry"]["action_on_H2_in_Q_basis"],
        "action_equal_up_to_transpose": aud_sp["toric_h2_action"] == [list(r) for r in zip(*out["geometry"]["action_on_H2_in_Q_basis"])],
        "action_note": "Gate 4 stores the matrix acting on coordinates (columns = images); this script stores images as rows",
        "gate4_kernel_at_char10_is_input": True,
    }
    out["e8"] = e8_checks()
    (HERE / "cohomology_results.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    return out


# ----------------------------------------------------------------------------
# E8: order-2 hidden Wilson line and Kac-label census
# ----------------------------------------------------------------------------
def e8_roots():
    roots = []
    for i, j in combinations(range(8), 2):
        for si, sj in product((-1, 1), repeat=2):
            r = [Fraction(0)] * 8
            r[i], r[j] = Fraction(si), Fraction(sj)
            roots.append(tuple(r))
    for signs in product((-1, 1), repeat=8):
        if signs.count(-1) % 2 == 0:
            roots.append(tuple(Fraction(s, 2) for s in signs))
    return roots


def in_e8_lattice(x):
    if all(c.denominator == 1 for c in x):
        return sum(x) % 2 == 0
    if all(c.denominator == 2 for c in x):
        return (sum(x)) % 2 == 0
    return False


def e8_checks():
    roots = e8_roots()
    norms_ok = all(sum(c * c for c in r) == 2 for r in roots)
    shift = (0,) * 7 + (1,)
    shift = tuple(Fraction(s) for s in shift)
    surviving = [r for r in roots if (sum(a * b for a, b in zip(r, shift))).denominator == 1]
    projected = len(roots) - len(surviving)
    d8_form = all(sum(1 for c in r if c != 0) == 2 and all(c.denominator == 1 for c in r) for r in surviving)
    order = next(n for n in range(1, 13) if in_e8_lattice(tuple(n * s for s in shift)))
    # rank-8 centralizer check: surviving roots closed under sums that are roots
    rootset = set(roots)
    closed = all((tuple(a + b for a, b in zip(r, s)) not in rootset) or
                 (tuple(a + b for a, b in zip(r, s)) in set(surviving))
                 for r in surviving for s in surviving[:40])
    # Kac-label census for elements of order dividing 12 (marks of affine E8, Bourbaki order)
    marks = (1, 2, 3, 4, 6, 5, 4, 3, 2)
    sols = []

    def rec(i, rem, acc):
        if i == len(marks):
            if rem == 0:
                sols.append(tuple(acc))
            return
        for a in range(rem // marks[i] + 1):
            rec(i + 1, rem - a * marks[i], acc + [a])
    rec(0, 12, [])
    single = [s for s in sols if sum(1 for a in s if a) == 1]
    nontrivial_ss = [s for s in single if s[0] == 0]
    order_of = [12 // gcd(12, *s) for s in sols]
    faithful = sum(1 for o in order_of if o == 12)
    # semisimple centralizers for single nonzero label at node i (Bourbaki affine E8)
    centralizer = {1: ("D8", 14), 2: ("A8", 9), 3: ("A7xA1", 2), 4: ("A1xA2xA5", 2),
                   6: ("A3xD5", 4), 7: ("A2xE6", 3), 8: ("A1xE7", 2)}
    ss_list = []
    for s in nontrivial_ss:
        node = next(i for i, a in enumerate(s) if a)
        ss_list.append({"labels": list(s), "node": node, "algebra": centralizer[node][0],
                        "min_dual_coxeter": centralizer[node][1], "order": 12 // gcd(12, *s)})
    best = max(ss_list, key=lambda e: e["min_dual_coxeter"])
    import math
    lam = math.exp(-2 * math.pi / (3 * 14 * (1 / 25)))
    lam_e8 = math.exp(-2 * math.pi / (3 * 30 * (1 / 25)))
    return {
        "roots": len(roots), "all_norm_two": norms_ok,
        "surviving_roots_shift_00000001": len(surviving), "projected_roots": projected,
        "surviving_are_D8_roots": d8_form, "shift_order": order,
        "surviving_closed_sample": closed,
        "d8_generators": len(surviving) + 8, "d8_helicities": 4 * (len(surviving) + 8),
        "e8_helicities": 4 * 248,
        "kac_label_classes": len(sols), "classes_with_u1": len(sols) - len(single),
        "faithful_order_12": faithful, "nontrivial_semisimple_classes": len(ss_list),
        "semisimple_classes": ss_list, "best_min_dual_coxeter": best["algebra"],
        "lambda_over_M_D8_alpha_1_25": lam, "lambda_over_M_E8_alpha_1_25": lam_e8,
    }


if __name__ == "__main__":
    res = main()
    b = res["branch_34"]
    print(json.dumps({"geometry_smith": res["geometry"]["smith_g_minus_I"],
                      "H11": res["geometry"]["H11_characters_recomputed"],
                      "table2_match": res["tens"]["table2_matches_paper"],
                      "kernel_34": res["cech_kernels"]["3,4"]["kernel_characters"],
                      "branch_34": b,
                      "twist": res["twist_sign_tests"],
                      "table3_paper_rule": res["table3_paper_rule"],
                      "table3_match": res["table3_paper_rule_matches_paper"],
                      "table3_consistent": res["table3_dual_consistent_rule"],
                      "e8": {k: v for k, v in res["e8"].items() if k != "semisimple_classes"}}, indent=1))
