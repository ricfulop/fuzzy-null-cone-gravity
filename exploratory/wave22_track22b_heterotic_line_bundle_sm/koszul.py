"""Koszul computation of line-bundle cohomology on complete intersections in products of
projective spaces, optionally as representations of a finite abelian group of monomial
substitutions with characters valued in {+1,-1}.

For a hypersurface (one defining equation p of multidegree N) the Koszul complex is the
short exact sequence 0 -> O_A(k-N) --p--> O_A(k) -> O_X(k) -> 0, so exactly
    H^q(X, O(k)) = coker(p: H^q(A,k-N) -> H^q(A,k))  (+)  ker(p: H^{q+1}(A,k-N) -> H^{q+1}(A,k)).
For several equations the code builds the E1 page and d1, and reports whether higher
differentials could act (flag 'needs_higher_differentials').
"""
from __future__ import annotations

from itertools import combinations

from ambient import AmbientGroup, act_on_basis, multiplication_matrix
from exact_linalg import PRIMES, matmul, rank_mod_p, rank_q, transpose


def _rank(mat, exact, prime):
    if mat is None or not mat or not mat[0]:
        return 0
    if exact:
        return rank_q(mat)
    return rank_mod_p(mat, prime)


class EquivariantData:
    """A finite abelian group acting by monomial substitutions on every factor.

    elements: list of group elements, each a list over factors of (perm, scal).
    characters: dict label -> list of values (+1/-1) aligned with elements.
    The first element must be the identity.
    """

    def __init__(self, elements, characters):
        self.elements = elements
        self.characters = characters
        self.order = len(elements)


def isotypic_basis(grp, eq, label):
    """Integer basis (as columns) of the chi-isotypic subspace of the ambient group grp."""
    if grp.dim == 0:
        return []
    chi = eq.characters[label]
    mats = [act_on_basis(g, grp) for g in eq.elements]
    cols = []
    seen = set()
    # Reynolds projector applied to each basis vector: sum_g chi(g) rho(g) e_j
    for j in range(grp.dim):
        v = [0] * grp.dim
        for c, m in zip(chi, mats):
            for i in range(grp.dim):
                if m[i][j]:
                    v[i] += c * m[i][j]
        if any(v):
            key = tuple(v)
            neg = tuple(-x for x in v)
            if key in seen or neg in seen:
                continue
            seen.add(key)
            cols.append(v)
    # the orbit vectors for distinct orbits are supported on disjoint basis sets, so they are
    # independent unless two coincide up to sign (removed above); verify exactly:
    if cols and rank_q(cols) != len(cols):
        raise RuntimeError("isotypic vectors not independent")
    return cols


def check_group_relations(grp, eq):
    """Verify rho is a genuine representation on grp: rho(g)rho(h) = rho(gh) on the 4 elements
    of an abelian group given with a multiplication table derived from the matrices."""
    mats = [act_on_basis(g, grp) for g in eq.elements]
    ident = mats[0]
    n = grp.dim
    for i in range(n):
        for j in range(n):
            if ident[i][j] != (1 if i == j else 0):
                return False
    # each product of two group matrices must equal some group matrix (closure) and commute
    for a in mats:
        for b in mats:
            ab = matmul(a, b)
            ba = matmul(b, a)
            if ab != ba:
                return False
            if ab not in mats:
                return False
    return True


def hypersurface_cohomology(dims, normal, k, poly, eq=None, exact=True, prime=PRIMES[0]):
    """Cohomology of O_X(k) on the hypersurface {poly = 0} of multidegree `normal` in A.

    Returns dict with 'h' (list of dims q=0..dimX) and, if eq given, 'h_chi'
    (dict label -> list of dims), plus bookkeeping of the maps used.
    """
    n_amb = sum(dims)
    dimx = n_amb - 1
    src_k = tuple(a - b for a, b in zip(k, normal))
    srcs = {}
    tgts = {}
    for q in range(n_amb + 1):
        srcs[q] = None
        tgts[q] = None
    s = AmbientGroup(dims, src_k)
    t = AmbientGroup(dims, k)
    info = {"src_q": s.q, "tgt_q": t.q, "src_dim": s.dim, "tgt_dim": t.dim}
    # ranks of the multiplication map in each degree (only one degree can be nonzero for each)
    mat = multiplication_matrix(s, t, poly) if (s.q is not None and t.q is not None) else None
    rank_total = _rank(mat, exact, prime) if mat is not None else 0
    # consistency: H^0 injectivity and top-degree surjectivity (X has no H^{dim A})
    if s.q == 0 and s.dim and rank_total != s.dim:
        raise RuntimeError("multiplication by p not injective on H^0")
    if t.q == n_amb and t.dim and not (s.q == t.q and rank_total == t.dim):
        raise RuntimeError("H^top(A,k) not killed: inconsistent Koszul data")
    h = [0] * (dimx + 1)
    # coker in degree t.q contributes to H^{t.q}(X); ker in degree s.q contributes to H^{s.q - 1}(X)
    if t.q is not None and t.dim > 0 and t.q <= dimx:
        h[t.q] += t.dim - (rank_total if (s.q == t.q) else 0)
    if s.q is not None and s.dim > 0 and 1 <= s.q <= dimx + 1:
        h[s.q - 1] += s.dim - (rank_total if (s.q == t.q) else 0)
    out = {"h": h, "map_rank": rank_total, "map_needed": bool(mat is not None), **info}
    if eq is not None:
        h_chi = {}
        for label in eq.characters:
            hc = [0] * (dimx + 1)
            sb = isotypic_basis(s, eq, label) if s.dim else []
            tb = isotypic_basis(t, eq, label) if t.dim else []
            r = 0
            if mat is not None and sb:
                img = matmul(mat, transpose(sb))  # columns = images of isotypic src vectors
                r = _rank(transpose(img), exact, prime)
            if t.q is not None and t.dim > 0 and t.q <= dimx:
                hc[t.q] += len(tb) - (r if s.q == t.q else 0)
            if s.q is not None and s.dim > 0 and 1 <= s.q <= dimx + 1:
                hc[s.q - 1] += len(sb) - (r if s.q == t.q else 0)
            h_chi[label] = hc
        out["h_chi"] = h_chi
    return out


def ci_cohomology_e1(dims, normals, k, polys, exact=True, prime=PRIMES[0]):
    """Complete intersection of several equations: E1 page of the Koszul spectral sequence and d1.

    E1^{-j,q} = (+)_{|J|=j} H^q(A, k - sum_{a in J} N_a).  The d1 differential is the Koszul map
    (multiplication by p_a with alternating signs).  Returns the E2 page and a flag telling whether
    any higher differential d_r (r >= 2) could be nonzero; when the flag is False, E2 = E_infinity and
    h^i(X, O(k)) = sum_{q-j=i} dim E2^{-j,q}.
    """
    K = len(normals)
    n_amb = sum(dims)
    terms = {}
    for j in range(K + 1):
        for J in combinations(range(K), j):
            kk = tuple(k[i] - sum(normals[a][i] for a in J) for i in range(len(dims)))
            terms[J] = AmbientGroup(dims, kk)
    # E1 dims by (j, q)
    e1 = {}
    for J, g in terms.items():
        if g.q is not None and g.dim:
            e1[(len(J), g.q)] = e1.get((len(J), g.q), 0) + g.dim
    # d1 ranks: from column j to column j-1 at fixed q
    d1_rank = {}
    for q in range(n_amb + 1):
        for j in range(1, K + 1):
            rows = []
            src_list = [J for J in terms if len(J) == j and terms[J].q == q and terms[J].dim]
            tgt_list = [J for J in terms if len(J) == j - 1 and terms[J].q == q and terms[J].dim]
            if not src_list or not tgt_list:
                continue
            tgt_off = {}
            off = 0
            for T in tgt_list:
                tgt_off[T] = off
                off += terms[T].dim
            src_off = {}
            soff = 0
            for S in src_list:
                src_off[S] = soff
                soff += terms[S].dim
            big = [[0] * soff for _ in range(off)]
            for S in src_list:
                for pos, a in enumerate(S):
                    T = tuple(x for x in S if x != a)
                    if T not in tgt_off:
                        continue
                    sign = -1 if pos % 2 else 1
                    m = multiplication_matrix(terms[S], terms[T], polys[a])
                    if m is None:
                        continue
                    for r_i, row in enumerate(m):
                        for c_i, val in enumerate(row):
                            if val:
                                big[tgt_off[T] + r_i][src_off[S] + c_i] += sign * val
            d1_rank[(j, q)] = _rank(big, exact, prime)
    e2 = {}
    for (j, q), d in e1.items():
        out_rank = d1_rank.get((j, q), 0)
        in_rank = d1_rank.get((j + 1, q), 0)
        val = d - out_rank - in_rank
        if val:
            e2[(j, q)] = val
    # higher differential d_r: E_r^{-j,q} -> E_r^{-j+r, q-r+1}, i.e. (j,q) -> (j-r, q-r+1)
    needs = False
    for (j, q) in e2:
        for r in range(2, K + 1):
            if (j - r, q - r + 1) in e2:
                needs = True
    h = [0] * (n_amb - K + 1)
    for (j, q), v in e2.items():
        i = q - j
        if 0 <= i < len(h):
            h[i] += v
        else:
            raise RuntimeError("E2 term outside range")
    return {"h": h, "e1": {f"{j},{q}": v for (j, q), v in e1.items()},
            "e2": {f"{j},{q}": v for (j, q), v in e2.items()}, "needs_higher_differentials": needs}
