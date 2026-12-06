"""Independent exact toric engine for the X24G audit.

Written from scratch for this audit; it does not import or copy Track 24G code.
Methods (deliberately different from 24G's dual-edge-length construction):

* facets of the 4d reflexive polytope from a floating hull, then exact integral
  normals checked on every lattice point;
* Hodge numbers by Batyrev's formula from tight-facet sets of lattice points;
* the star triangulation from published heights: candidate lower facets from a
  floating hull with the origin pushed down, each cone then certified by an exact
  rational lifting inequality, plus wall pairing and a volume sum;
* ambient intersection numbers by the linear-relation recursion
  D_i * (monomial on face U) = -(1/<m,v_i>) sum_{rho in link U} <m,v_rho> D_rho * (...),
  with m orthogonal to the other rays of U, and CY triple numbers
  kappa_ijk = sum_l A(i,j,k,l) for X = sum_l D_l.
"""

from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product

import numpy as np
from scipy.spatial import ConvexHull


# ---------------------------------------------------------------- exact algebra

def _frac_rows(rows):
    return [[Fraction(x) for x in row] for row in rows]


def rank_q(rows):
    """Exact rank over Q."""
    m = _frac_rows(rows)
    if not m:
        return 0
    rank, ncols = 0, len(m[0])
    for col in range(ncols):
        pivot = next((r for r in range(rank, len(m)) if m[r][col] != 0), None)
        if pivot is None:
            continue
        m[rank], m[pivot] = m[pivot], m[rank]
        p = m[rank][col]
        for r in range(rank + 1, len(m)):
            if m[r][col]:
                f = m[r][col] / p
                m[r] = [a - f * b for a, b in zip(m[r], m[rank])]
        rank += 1
        if rank == len(m):
            break
    return rank


def det_q(rows):
    m = _frac_rows(rows)
    n, det = len(m), Fraction(1)
    for col in range(n):
        pivot = next((r for r in range(col, n) if m[r][col] != 0), None)
        if pivot is None:
            return Fraction(0)
        if pivot != col:
            m[col], m[pivot] = m[pivot], m[col]
            det = -det
        p = m[col][col]
        det *= p
        for r in range(col + 1, n):
            if m[r][col]:
                f = m[r][col] / p
                m[r] = [a - f * b for a, b in zip(m[r], m[col])]
    return det


def solve_q(a, b):
    """Solve the square system a x = b exactly; raises if singular."""
    n = len(a)
    m = [list(map(Fraction, row)) + [Fraction(rhs)] for row, rhs in zip(a, b)]
    for col in range(n):
        pivot = next((r for r in range(col, n) if m[r][col] != 0), None)
        if pivot is None:
            raise ValueError("singular system")
        m[col], m[pivot] = m[pivot], m[col]
        p = m[col][col]
        m[col] = [x / p for x in m[col]]
        for r in range(n):
            if r != col and m[r][col]:
                f = m[r][col]
                m[r] = [x - f * y for x, y in zip(m[r], m[col])]
    return [m[r][n] for r in range(n)]


def nullspace_q(rows, ncols):
    """Basis of {x : rows x = 0} over Q."""
    m = _frac_rows(rows)
    pivots, rank = [], 0
    for col in range(ncols):
        pivot = next((r for r in range(rank, len(m)) if m[r][col] != 0), None)
        if pivot is None:
            continue
        m[rank], m[pivot] = m[pivot], m[rank]
        p = m[rank][col]
        m[rank] = [x / p for x in m[rank]]
        for r in range(len(m)):
            if r != rank and m[r][col]:
                f = m[r][col]
                m[r] = [x - f * y for x, y in zip(m[r], m[rank])]
        pivots.append(col)
        rank += 1
    free = [c for c in range(ncols) if c not in pivots]
    basis = []
    for f in free:
        x = [Fraction(0)] * ncols
        x[f] = Fraction(1)
        for r, pc in enumerate(pivots):
            x[pc] = -m[r][f]
        basis.append(x)
    return basis


def inertia_q(matrix):
    """(n_plus, n_minus, n_zero) of a symmetric rational matrix, by exact congruence."""
    m = _frac_rows(matrix)
    n = len(m)
    plus = minus = 0
    active = list(range(n))
    while active:
        piv = next((i for i in active if m[i][i] != 0), None)
        if piv is None:
            pair = next(((i, j) for i in active for j in active if i < j and m[i][j] != 0), None)
            if pair is None:
                break
            i, j = pair  # e_i -> e_i + e_j gives diagonal 2 m_ij != 0
            for k in range(n):
                m[i][k] += m[j][k]
            for k in range(n):
                m[k][i] += m[k][j]
            piv = i
        d = m[piv][piv]
        if d > 0:
            plus += 1
        else:
            minus += 1
        rest = [i for i in active if i != piv]
        for i in rest:
            if m[i][piv]:
                f = m[i][piv] / d
                for k in rest:
                    m[i][k] -= f * m[piv][k]
        for i in rest:
            m[i][piv] = m[piv][i] = Fraction(0)
        active = rest
    return plus, minus, n - plus - minus


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


# ---------------------------------------------------------------- polytope data

class Reflexive:
    """A 4d reflexive polytope given by its lattice points (origin first)."""

    def __init__(self, points, dual_points=None):
        self.points = [tuple(int(x) for x in p) for p in points]
        if self.points[0] != (0, 0, 0, 0):
            raise ValueError("origin must be the first point")
        arr = np.array(self.points, dtype=float)
        hull = ConvexHull(arr)
        normals = set()
        for eq in hull.equations:
            # every point on this hull facet (float screen), then an exactly independent 4-subset
            on = [i for i, p in enumerate(arr) if abs(float(np.dot(eq[:4], p)) + eq[4]) < 1e-7]
            basis = []
            for i in on:
                if rank_q([self.points[j] for j in basis + [i]]) == len(basis) + 1:
                    basis.append(i)
                if len(basis) == 4:
                    break
            if len(basis) < 4:
                raise ValueError("hull facet without four independent lattice points")
            u = solve_q([self.points[i] for i in basis], [-1] * 4)
            if any(x.denominator != 1 for x in u):
                raise ValueError("non-integral facet normal: polytope not reflexive")
            if any(dot(u, self.points[i]) != -1 for i in on):
                raise ValueError("facet points off the exact facet hyperplane")
            normals.add(tuple(int(x) for x in u))
        self.normals = sorted(normals)
        for p in self.points:
            if min(dot(u, p) for u in self.normals) < -1:
                raise ValueError("point outside polytope")
        self.tight = [frozenset(k for k, u in enumerate(self.normals) if dot(u, p) == -1)
                      for p in self.points]
        self.vertices = [i for i, t in enumerate(self.tight) if self._rank(t) == 4]
        self.face_dim = [4 - self._rank(t) if t else 4 for t in self.tight]
        self._check_all_points()
        self.dual = self._dual_points()
        if dual_points is not None:
            given = sorted(tuple(int(x) for x in p) for p in dual_points)
            if given != sorted(self.dual):
                raise ValueError("published dual points differ from the computed ones")
        vert = [self.points[i] for i in self.vertices]
        self.dual_tight = {u: frozenset(k for k, v in zip(self.vertices, vert) if dot(u, v) == -1)
                           for u in self.dual}

    def _rank(self, tight):
        return rank_q([self.normals[k] for k in tight]) if tight else 0

    def _box_points(self, verts, normals):
        lo = np.min(np.array(verts), axis=0)
        hi = np.max(np.array(verts), axis=0)
        grids = np.meshgrid(*[np.arange(a, b + 1) for a, b in zip(lo, hi)], indexing="ij")
        cand = np.stack([g.ravel() for g in grids], axis=1)
        ok = np.all(cand @ np.array(normals).T >= -1, axis=1)
        return {tuple(int(x) for x in row) for row in cand[ok]}

    def _check_all_points(self):
        verts = [self.points[i] for i in self.vertices]
        if self._box_points(verts, self.normals) != set(self.points):
            raise ValueError("published point list is not all lattice points of the polytope")

    def _dual_points(self):
        verts = [self.points[i] for i in self.vertices]
        return sorted(self._box_points(self.normals, verts))

    def face_vertices(self, i):
        """Vertex set (as point indices) of the minimal face containing point i."""
        t = self.tight[i]
        return frozenset(v for v in self.vertices if t <= self.tight[v])

    def dual_interior_count(self, i):
        """l*(F^dual) for the minimal face F containing point i."""
        fv = self.face_vertices(i)
        return sum(1 for u in self.dual if self.dual_tight[u] == fv)

    def hodge(self):
        groups = {}
        for i, t in enumerate(self.tight):
            if t:
                groups.setdefault(t, []).append(i)
        facet_interior = sum(len(v) for t, v in groups.items() if self._rank(t) == 1)
        two_face_term = sum(len(v) * self.dual_interior_count(v[0])
                            for t, v in groups.items() if self._rank(t) == 2)
        h11 = len(self.points) - 5 - facet_interior + two_face_term
        # mirror side: lattice points of the dual polytope grouped by tight vertex sets
        dgroups = {}
        for u, t in self.dual_tight.items():
            if t:
                dgroups.setdefault(t, []).append(u)
        def drank(t):
            return rank_q([self.points[v] for v in t])
        dfacet = sum(len(v) for t, v in dgroups.items() if drank(t) == 1)
        dtwo = 0
        for t, us in dgroups.items():
            if drank(t) == 2:
                # the dual face of this 2-face of Delta is the edge of Delta* with vertex set t
                edge_interior = sum(1 for i in range(len(self.points))
                                    if self.tight[i] and self.face_vertices(i) == t)
                dtwo += len(us) * edge_interior
        h21 = len(self.dual) - 5 - dfacet + dtwo
        return h11, h21

    def braun(self, i):
        """h^bullet(O_D) of the toric divisor of point i (Braun 1712.04946 Eq. 2.7)."""
        g = self.dual_interior_count(i)
        dim = self.face_dim[i]
        if dim == 0:
            return (1, 0, g)
        if dim == 1:
            return (1, g, 0)
        if dim == 2:
            return (1 + g, 0, 0)
        return (0, 0, 0)


# ---------------------------------------------------------------- triangulation

def star_triangulation(points, heights, active, normals):
    """Regular star triangulation of the active points from published heights.

    With the origin lifted to minus infinity, the regular star triangulation is
    the cone over the regular triangulation of each facet's active points with
    the same heights (on a facet <u,p> = -1 every affine function is linear, and
    points of other facets lie strictly above any facet cone's lift in that
    limit). Each facet is triangulated from its own lower hull, and every cone
    carries an exact certificate: the linear function through its lifted rays is
    strictly below every other lifted active point of the same facet.
    Returns cones as sorted 4-tuples of point indices.
    """
    h = {i: Fraction(heights[i]) for i in active}
    facet_points = {}
    cones = set()
    strategies_used = []
    for u in normals:
        F = [i for i in active if dot(u, points[i]) == -1]
        facet_points[tuple(u)] = F
        if len(F) == 4:
            cones.add(tuple(sorted(F)))
            continue
        base = points[F[0]]
        diffs = [[p - q for p, q in zip(points[i], base)] for i in F]
        axes = next(c for c in combinations(range(4), 3)
                    if rank_q([[d[k] for k in c] for d in diffs]) == 3)
        facet_vol = round(ConvexHull(np.array([[0, 0, 0, 0]] + [points[i] for i in F], float)).volume * 24)
        for strategy in range(len(_HULL_STRATEGIES)):
            cells = _facet_lower_cells(points, F, h, axes, strategy)
            if (cells is not None and sum(abs(det_q([points[i] for i in c])) for c in cells) == facet_vol
                    and all(_lift_certified(points, F, h, c) for c in cells)):
                break
        else:
            raise ValueError(f"no hull strategy gives an exactly certified triangulation of facet {u}")
        strategies_used.append(_HULL_STRATEGIES[strategy][0])
        cones.update(cells)
    certified = []
    for cone in sorted(cones):
        owners = [u for u, F in facet_points.items() if set(cone) <= set(F)]
        if len(owners) != 1:
            raise ValueError(f"cone {cone} not in exactly one facet")
        if not _lift_certified(points, facet_points[owners[0]], h, cone):
            raise ValueError(f"cone {cone} fails the exact lifting certificate")
        certified.append(cone)
    walls = {}
    for cone in certified:
        for wall in combinations(cone, 3):
            walls.setdefault(wall, []).append(cone)
    if any(len(v) != 2 for v in walls.values()):
        raise ValueError("wall pairing fails: triangulation not a closed star")
    used = {i for c in certified for i in c}
    if used != set(active):
        raise ValueError("triangulation is not fine on the active points")
    vol = sum(abs(det_q([points[i] for i in c])) for c in certified)
    hull_vol = ConvexHull(np.array([points[i] for i in [0] + list(active)], float)).volume * 24
    if abs(float(vol) - hull_vol) > 1e-6 * hull_vol:
        raise ValueError("normalized volume mismatch")
    counts = {name: strategies_used.count(name) for name, _, _ in _HULL_STRATEGIES if name in strategies_used}
    return certified, walls, int(vol), counts


# Floating lower-hull strategies, tried in order per facet. Whatever a strategy
# returns is accepted only if every cell passes the exact lifting certificate
# and the cells' normalized volumes add up to the facet cone's, so a strategy
# can only change how fast a certified answer is found, never the answer
# (for generic heights the regular triangulation is unique).
_HULL_STRATEGIES = (
    ("plain", False, None),                    # raw heights, scipy defaults
    ("affine_reduced", True, None),            # subtract the least-squares affine part (same triangulation)
    ("affine_reduced_Q12", True, "Qt Qbb Qc Qz Q12"),
    ("affine_reduced_QJ", True, "QJ Qbb Qc Qz"),
)


def _facet_lower_cells(points, F, h, axes, strategy):
    _, reduce_affine, options = _HULL_STRATEGIES[strategy]
    coords = np.array([[points[i][k] for k in axes] for i in F], float)
    if reduce_affine:
        # exact: subtract the affine function through the first 4 independent points,
        # then rescale; regular subdivisions are invariant under both operations
        hv = [h[i] for i in F]
        idx = [0]
        for k in range(1, len(F)):
            trial = idx + [k]
            if rank_q([[points[F[j]][a] - points[F[idx[0]]][a] for a in axes] for j in trial[1:]]) == len(trial) - 1:
                idx = trial
            if len(idx) == 4:
                break
        A = [[Fraction(1)] + [Fraction(points[F[j]][a]) for a in axes] for j in idx]
        coef = solve_q(A, [hv[j] for j in idx])
        red = [hv[j] - coef[0] - sum(coef[1 + m] * points[F[j]][a] for m, a in enumerate(axes)) for j in range(len(F))]
        scale = max(abs(x) for x in red) or Fraction(1)
        hcol = [float(x / scale) for x in red]
    else:
        hcol = [float(h[i]) for i in F]
    lifted = np.column_stack([coords, np.array(hcol)])
    try:
        hull = ConvexHull(lifted, qhull_options=options) if options else ConvexHull(lifted)
    except Exception:  # qhull precision errors: let the next strategy try
        return None
    cells = set()
    for eq, simplex in zip(hull.equations, hull.simplices):
        if eq[3] >= -1e-12:
            continue
        cells.add(tuple(sorted(F[k] for k in simplex)))
    return cells


def _lift_certified(points, F, h, cell):
    """Exact: the linear function through the lifted rays of the cell lies strictly
    below every other lifted point of the facet (so the cell is a lower face)."""
    if len(set(cell)) != 4 or det_q([points[i] for i in cell]) == 0:
        return False
    a = solve_q([points[i] for i in cell], [h[i] for i in cell])
    return all(h[q] - dot(a, points[q]) > 0 for q in F if q not in cell)


# ---------------------------------------------------------------- intersection ring

class Ring:
    """Ambient intersection numbers by linear-relation recursion; CY triple numbers."""

    def __init__(self, points, cones):
        self.v = points
        self.link = {}
        self.mult = {}
        for cone in cones:
            self.mult[frozenset(cone)] = abs(int(det_q([points[i] for i in cone])))
            for k in range(1, 5):
                for sub in combinations(cone, k):
                    self.link.setdefault(frozenset(sub), set()).update(set(cone) - set(sub))
        self._A = lru_cache(maxsize=None)(self._ambient)
        self._kappa = {}

    def is_face(self, s):
        return frozenset(s) in self.link

    def _m_vector(self, i, others):
        rows = [self.v[u] for u in others]
        basis = nullspace_q(rows, 4) if rows else [[Fraction(int(k == j)) for k in range(4)] for j in range(4)]
        for m in basis:
            if dot(m, self.v[i]) != 0:
                return m
        raise ValueError("no separating dual vector: face not simplicial")

    def _ambient(self, mono):
        support = frozenset(mono)
        if support not in self.link:
            return Fraction(0)
        if len(support) == 4:
            return Fraction(1, self.mult[support])
        counts = {x: mono.count(x) for x in support}
        i = min(x for x, c in counts.items() if c >= 2)
        m = self._m_vector(i, sorted(support - {i}))
        rest = list(mono)
        rest.remove(i)
        total = Fraction(0)
        for rho in self.link[support]:
            c = dot(m, self.v[rho])
            if c:
                total += c * self._A(tuple(sorted(rest + [rho])))
        return -total / dot(m, self.v[i])

    def A(self, *mono):
        return self._A(tuple(sorted(mono)))

    def kappa(self, i, j, k):
        key = tuple(sorted((i, j, k)))
        if key in self._kappa:
            return self._kappa[key]
        support = frozenset(key)
        if support not in self.link:
            value = Fraction(0)
        else:
            value = sum((self.A(*key, l) for l in support | self.link[support]), Fraction(0))
        self._kappa[key] = value
        return value

    def neighbours(self, s):
        """Rays sharing a 2-cone with s."""
        return sorted(self.link.get(frozenset([s]), set()))

    def c2_dot(self, k):
        nbrs = [k] + self.neighbours(k)
        total = Fraction(0)
        for a, b in combinations(sorted(set(nbrs)), 2):
            total += self.kappa(a, b, k)
        # pairs not involving k's star give zero; pairs (a,a) are excluded (i<j)
        return total


def class_rank(active, rays, subset):
    """Rank of the toric divisor classes {D_j : j in subset} in Pic(V)_Q.

    Computed as rank([e_subset ; linear relations]) - 4, with the four linear
    relations (<m, v_rho>)_rho for the standard basis m. This is an exact
    matrix rank, not the closed formula used by Track 24G.
    """
    pos = {r: k for k, r in enumerate(active)}
    rows = []
    for j in sorted(set(subset)):
        row = [0] * len(active)
        row[pos[j]] = 1
        rows.append(row)
    for a in range(4):
        rows.append([rays[r][a] for r in active])
    return rank_q(rows) - 4
