"""Replay of voxel's dual-mirror fan crosswalk for KS_74_4_04 (boards #1948, #1955, #2320, #2338, #2353, #2364, #2476, #2742, #2914, #3310, #3870, #3904, #3946 and #4013; decisions D29 to D45).

Voxel's export, schema wave25-dual-mirror-fan-crosswalk/v1 from B6b commit fcc57db5, is pinned here byte for byte as
inputs/voxel_ks74_4_04_dual_mirror_fan_crosswalk.json (sha256 832e4be6...5ddd). The replay checks its fan-level claims
against the lane's own pinned inputs: the bridge's U and the handoff's KS_74_4_04 vertices. All arithmetic is exact
integer arithmetic.

Checks: the frame map is the pinned U with det 1; each mirror fan has eight active rays, its stated cone count and
normalized volume 34 (the sum of |det| over its cones); mapping the source cones by U gives 13 shared cones, 2
source-only and 3 target-only cones, each list as exported; the replaced cones have volume 5 on each side; the five
circuit rays satisfy the exported affine relation with weights (1, -2, -2, 4, -1); each fan's cones form a closed
pseudomanifold (every triangle lies in exactly two cones) with Euler characteristic 0; and the target's active rays
lie on the boundary of conv(dual_vertices_M), with the ninth boundary point (-1, 0, 0, 0) not a fan ray.

Mirror restriction (boards #1961 and #1980; D30): the anticanonical polytope of the eight active rays has the pinned
primal vertices as its vertices, found by exact enumeration, and 100 lattice points. With the circuit rays v0 to v4 in
CIRCUIT_RAYS order, the source wall is the triangle {v1, v2, v4} and the target wall is the edge {v0, v3}. The cones
that contain each wall give 3 and 7 exceptional strata, and each stratum has the single anticanonical monomial
(1, -1, -1, -1), which is -1 on all five circuit rays. That unique monomial is the input to the standard toric statement
that a generic anticanonical hypersurface misses those orbits. The statement is cited, not re-derived here.

Exchange (boards #2029 and #2045; D31): the involution T of board #2029, transcribed as EXCHANGE, has T^2 = I and
det T = -1, and maps the 16 target cones and the 15 mapped source cones (U T U^-1) onto themselves. It permutes the ten
exceptional strata and fixes the unique monomial, as its dual action on the anticanonical lattice requires. On the 100 monomials it fixes 18 and exchanges the other 82
in 41 pairs (board #2151; D32).

Odd family (board #2186; D33): odd sections are supported on the exchanged monomials, the 82 that T moves. The total
normal degree of a monomial along a stratum, the sum over its rays of 1 + <w, v>, is the order to which a section with
that monomial vanishes along the stratum's orbit. On the target wall {v0, v3} the smallest such degree is 2, reached by
4 monomials at exponents (1, 1) and 2 at (2, 0), with exponents ordered (v0, v3). Every target stratum has smallest
degree at least 2, the source strata have 1, 3 and 1, and the wall cone is smooth (a 2 x 2 minor of its rays is -1).
The consequences for singularity and smoothness of the hypersurface follow from these orders by standard multiplicity
facts, which are cited, not re-derived.

Global components and chart (boards #2261 and #2291; D34): each exchanged pair differs by a power of t = chi^(0,0,0,1),
since w - Tw = (0, 0, 0, k) with k = w0 + w1 - 2 w2 + 2 w3 nonzero, so every odd basis section is divisible by t - 1.
The minimum toric vanishing order over the exchanged monomials is 1 on v0 and 0 on the other seven active rays, and 12
of the 41 pairs have |k| = 1. On the unimodular target cone {v0, v3, v1, v2}, with chart coordinates (x, y, z, w) on
those rays, the exchanged monomials have x-exponent at least 1 and unequal z and w exponents, so every odd basis section
is divisible by x (z - w); the chart's degree-3 monomials form two pairs. The multiplicity-one and triple-crossing
statements of those boards, and the dense-orbit normal form of board #2236, are not replayed. They rest on generic
coefficients or on polynomial algebra, which photon checked with SymPy (boards #2268 and #2277).

Even family, orbit by orbit (board #2320; D35): the toric orbit of a cone tau, in either fan, is O(tau), and the zero
cone gives the dense torus. A monomial w survives on O(tau) when <w, v> = -1 for every ray v of tau, which is exactly when
its section does not vanish there. Each fan has 77 (source) and 81 (target) orbits, zero cone included, and each orbit
keeps a surviving monomial. On 71 source and 75 target orbits a fixed monomial survives. On the other six of each fan,
every surviving monomial is exchanged with a partner that does not survive, so the even section w + Tw restricts to the
single monomial w. An orbit is singular exactly when its cone is not saturated (the rays are primitive, so the chart of
the cone is a quotient of C^k by a group of order the gcd of its maximal minors, and that group has no pseudo-reflections).
There are 16 singular orbits on the source fan and 18 on the target fan, each with one surviving monomial. Together they
carry five monomials, three fixed and one exchanged pair, which gives four independent even coefficients. Taking those
nonzero avoids the singular orbits. The genericity and Bertini steps that follow are cited, not re-derived.

Odd residual and six-monomial orbits (boards #2338, #2353 and #2364; D36): dividing the odd pair of a monomial w with
k(w) = -1 by (1 - t) chi^p0, for p0 = (-1, 0, -1, -1), leaves chi^(w - p0). The twelve such residual exponents lie in the
fixed lattice and generate it (invariant factors 1, 1, 1). The gap-two pair (-1, -1, -1, -1) and (-1, -1, -1, 1) gives
q = (0, -1, 0, 0), with k(q) = -1, and q + Tq = (0, -2, 0, 1), which lies in that lattice. For the six-monomial even section, the five monomials of
D35 with (-1, -1, -1, 0) added, the two fans carry 84 orbits in all. Seven orbits carry none of the five monomials, and
five carry none of the six: two of dimension 3 and three of dimension 4. Each of the five is saturated and has a normal
ray with exactly one first-order monomial. Of the 79 orbits with a surviving monomial, 75 have affinely independent
supports. The other four each have one affine relation, and the 2-cone's is the circuit (8, -7, -7, 6). Its circuit
number is 8^8 6^6 / 7^14 = 782757789696 / 678223072849, which is not 1. The discriminant of the six-monomial section (board #2389,
checked by photon in #2437) is taken up in D37. The Jacobian and fiber statements of #2363 are not replayed.

Six-monomial export (board #2476; D37): voxel's export of the six-monomial even section is pinned as
inputs/voxel_ks74_4_04_six_monomial_even_mirror.json (sha256 0e051ec8...beb9, 42,904 bytes) and checked orbit by orbit
against the lane's own computation. Its crosswalk digest is the pinned crosswalk export. Its 84 cones are the lane's 84
toric orbits, each listed in the fans its phases name. Its surviving indices and saturation indices (the gcd of the
maximal minors) agree with the lane on every orbit, and its check labels agree with the surviving monomials, with counts
75, 3, 5 and 1. The four dependent orbits carry one-dimensional primitive integer relations, and the 2-cone's is the
circuit (8, -7, -7, 6) of D36. On the critical 2-cone, the normal exponents (4, 0) and (0, 2) and the index 4 of the three
character differences are exact arithmetic, and so are the discriminant's ratio at the specialization (8, -7, -7, 6, 1, 1)
and the determinant -37632 of the exported normalized log-Hessian. The analytic type of the
discriminant stays peer-reported, and its sign branches are replayed in D39 below. Photon checked the four critical points with SymPy (boards #2515 and #2569), and the
1/15 support-minimality claim of #2497 is checked by photon in #2516.

Primal ray list (board #2742, the pinning asked for in #2145; D38): pulsar's artifact at commit 836d600f is pinned as
inputs/pulsar_836d600f_case1_crosswalk_and_primal_rays.json (sha256 a479941a...a67ba, 21,848 bytes). The Case I marks it
cites are inputs/prism_b1b_case1_p2_marks.json, whose bytes have the digest the artifact cites (sha256 f98c46a1...3bb). The artifact's 100 primal points are the
lattice points of the polytope cut out by the pinned active rays, with the origin first and the rest in lexicographic
order. Its seven dual vertices are the facet-defining active rays, and the 78 points on two or more facets are the rays,
leaving 21 in the relative interior of a facet. The exchange permutes the list with 18 fixed points, the pairing identity
holds for the eight pinned rays, and (1, 1, 1, 1) is preserved mod 2. Points 11 and 13, (-1, -1, 1, 1) and (-1, -1, 1, 3),
are exchanged by T, and their star lists, as lists of ray indices, sit at the listed coordinates with T carrying each list onto
the other. That is a statement about the index labels only (D41). Board #3070 rebuilds both canonical fan hashes from this
ray pin and reports that the transported exchange keeps only 77 maximal cones and does not carry the bulk intersection
tensor; that is peer-reported here, since no cones or cubic data are pinned. The five
KS_74_4_04 crosswalk records put their target rays and star vertices at the listed coordinates, all on rays. The four
matched records join the pinned marks on the full 64-hex digest, the three unmatched digests appear in no pinned mark,
and the summary counts agree. The fans behind the digests are not pinned, so the star adjacency, the KS_74_4_05 records
and the KS_74_4_28 R69 contraction audit (other polytopes, with no pinned list) stay peer-reported. Of the artifact's
stated 10 by 100 pairing, 8 by 100 is replayed, since its other two rows are not pinned.

Sign branches (board #2914; D39): the translation by (zeta, zeta, zeta^-2, zeta^2), zeta = exp(2 pi i/16), has exponent
u = (1, 1, -2, 2), and its character on a monomial w is zeta^(w . u). On the six monomials that is +1 on a, c, (1, -1, -1, -1)
and (-1, 3, 0, -1), and -1 on the exchanged pair, which is the (1, -1, -1, 1, 1, 1) of the export's order, so the translation
sends b to -b. The exchange's transpose inverts u, and 2u is not 0 mod 16, so conjugating the exchange by the translation
changes it. The circuit's multiplier product is +1, so a^8 c^6 / b^14 is unchanged, while s = a^4 c^3 / b^7 changes sign: the
critical specialization (8, -7, -7, 6, 1, 1) lies on s = -K and its translate (8, 7, 7, 6, 1, 1) on s = +K, with K = 8^4 6^3 / 7^7
and K^2 the discriminant value. The sign comes from the half-difference (b1 - b2)/2 = (0, 0, 0, -4), whose character is -1,
while the midpoint m that carries the relation has trivial character, k(m) = 0. The sixteenth-root translations that commute
with the exchange are exactly those whose fourth exponent is 0 mod 16. The five coefficient weights (a, m, c, u1, u2), with m
the midpoint of the pair, have affine kernel spanned by (4, -7, 3, 0, 0), and with the fourth coordinate kept their affine
invariant factors are (1, 1, 1, 4). The six monomials give (1, 1, 1, 4, 8) affine and (1, 1, 1, 8) linear, as D42 replays.
The torus-isomorphism argument and the complete invariant as an orbit statement stay peer-reported.

Voxel's commuting-torus Smith matrix (board #3310; D42) is the same weight matrix with its fourth coordinate dropped, on the
commuting torus z_4 = 1. Its five rows are the first three exponents of a, b, c, u1 and u2 with the scaling weight 1
prepended, and b1 and b2 give one row. The checks rebuild the rows from the pinned export, reduce them by the first row to
the block (0, 0, 3), (0, 0, 7), (0, 4, 1), (2, 0, 0), compute the invariant factors (1, 1, 2, 4), verify that (4, -7, 3, 0, 0)
is a primitive relation among the rows with rank 4, and compare the rows with the D39 affine matrix. The six-monomial factors
above are replayed on the full torus in the same step. The step from the rank and the relation to the connected subtorus and
the orbit invariant is cited from #3310 and not re-derived.

Dual face of the edge (board #4013; D44): pulsar's confirmation that F(99, 82) is the M-side dual face of the N-edge
conv(v99, v82) is replayed against the pinned primal list and active rays. The four facets through the two points meet only
in them, and the dual face has exactly the five pinned M-side lattice points, which span a two-dimensional face.

Critical orbit and sign flip (boards #3946 and #3904; D45): on the pinned six-monomial export, the circuit values (8, -7, -7, 6) give u^3/t = -7a/(8b) and u^4 = -6b/(7c). The exchanged pair carries equal b, so the third ratio gives t^8 = 1, and eliminating u gives t^4 = -K/I with I = a^4 c^3/b^7 and K = 8^4 6^3/7^7. The orbit is computed exactly in Q(exp(2 pi i/8)): on I = -K, two rational points and one orbit over Q(i); on I = +K, one orbit of size four over Q(zeta8) with no real point; the translation (zeta, zeta, zeta^-2, zeta^2) carries the first locus onto the second. For the sign flip, the exponents give z4^8 = 1 (the pair stays equal), z4^28 = -1 (I changes sign) and z1^2 = z4 (the u2/a ratio stays unchanged). Every admissible z1 is a primitive sixteenth root, so the field is Q(zeta16), and no real rescaling flips the sign.

Not replayed: voxel's chamber-level claims (board #1953: Mori chambers), photon's GV continuation across the wall
(board #1975), the flop-freeness and Kahler-cone conclusion drawn from it (board #1980), period and flux transport
(boards #1991, #1996 and #2009), and the flux-box claims of board #2029. Those rest on B6b's toric
and GLSM code and on the primal fan, which this lane does not pin, so they stay peer-reported. The primal R11 and R13 claims of board #2029 are replayed in D38 only against the pinned primal list: the fan behind them is not pinned, so the star adjacency and the fan digests stay peer-reported. Board #3070's findings on the same exchange (462 of 678 cubic entries and 45 of 74 c2 pairings differ after transport) are peer-reported for the same reason. The genericity and Bertini steps of boards #2320 and #2338 are not replayed. The discriminant of board #2389 is
replayed in D37 only as exact arithmetic on the pinned export; its analytic type stays with photon's
SymPy checks (boards #2437, #2515 and #2569), and the translation step of #2914 is replayed in D39 as exact arithmetic only.
"""

from __future__ import annotations

import hashlib
import itertools
import math
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import strict_json as sj  # noqa: E402

EXPORT =HERE / "inputs" / "voxel_ks74_4_04_dual_mirror_fan_crosswalk.json"
EXPORT_SHA256 = "832e4be67684b1063dfdd856f83c0464c821333751f84a8b612e4ba2f5d95ddd"
BRIDGE = HERE / "inputs" / "prism_b1b_sl4z_bridge_ks74_4_04.json"
HANDOFF = HERE / "inputs" / "prism_b1b_to_b2_handoff.json"
TARGET = "KS_74_4_04"
SCHEMA = "wave25-dual-mirror-fan-crosswalk/v1"
SOURCE_COMMIT = "fcc57db5"
ACTIVE_TARGET = frozenset(
    {(-4, -2, 0, -1), (-3, -1, -2, 1), (-2, -1, 0, 0), (-1, -1, 2, -1),
     (0, 0, 0, 1), (0, 0, 1, 0), (0, 1, 0, 0), (1, 0, 0, 0)}
)
FACET_POINT = (-1, 0, 0, 0)
CIRCUIT_RAYS = ((-2, -1, 0, 0), (-1, -1, 2, -1), (0, 0, 0, 1), (0, 0, 1, 0), (0, 1, 0, 0))
WEIGHTS = (1, -2, -2, 4, -1)
CHART_RAYS = (CIRCUIT_RAYS[0], CIRCUIT_RAYS[3], CIRCUIT_RAYS[1], CIRCUIT_RAYS[2])  # (v0, v3, v1, v2): board #2261's chart
STRATUM_MONOMIAL = (1, -1, -1, -1)
ANTICANONICAL_POINTS = 100  # the origin and the 99 non-origin boundary points of the primal side
EXCHANGE = ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (-1, -1, 2, -1))  # board #2029, transcribed; checked here
IDENTITY4 = ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))
RESIDUAL_BASE = (-1, 0, -1, -1)  # board #2338's p0: the odd pairs are divided by (1 - t) chi^p0
SECTION_FIVE = frozenset({(1, -1, -1, -1), (-1, 3, 0, -1), (-1, -1, 6, 7), (-1, -1, 2, -1), (-1, -1, 2, 7)})  # board #2320
SECTION_SIX = SECTION_FIVE | {(-1, -1, -1, 0)}  # board #2353: the five monomials, with (-1, -1, -1, 0) added
SIX_CIRCUIT = {(-1, -1, -1, 0): 8, (-1, -1, 2, -1): -7, (-1, -1, 2, 7): -7, (-1, -1, 6, 7): 6}  # board #2364's relation
SIX_EXPORT = HERE / "inputs" / "voxel_ks74_4_04_six_monomial_even_mirror.json"  # board #2476, pinned by the digest below
SIX_EXPORT_SHA256 = "0e051ec84f3089515396657ed920655fdaa5108a84daf189dec9af569582beb9"
SIX_SCHEMA = "wave25-ks74-4-04-six-monomial-even-mirror/v1"
SIX_CONDITION = "a^8 c^6 / b^14 = 782757789696/678223072849"
SIX_LABEL_COUNTS = {
    "independent_affine_columns": 75,
    "relation_forces_zero_monomial_value": 3,
    "unique_normal_linear_term": 5,
    "unit_coefficient_circuit_product_nonunit": 1,
}
PRIMAL = HERE / "inputs" / "pulsar_836d600f_case1_crosswalk_and_primal_rays.json"  # board #2742, pinned by the digest below
PRIMAL_SHA256 = "a479941ad7f5efcc267900f8fc81d557e5a684c8bd566faa7c979349c7fa67ba"
PRIMAL_SCHEMA = "wave25_B2_case1_crosswalk_and_primal_rays_v1"
MARKS = HERE / "inputs" / "prism_b1b_case1_p2_marks.json"  # the Case I marks that the primal artifact cites by digest
MARKS_SHA256 = "f98c46a15ba48755bdc474f8b98c0d73c2f7e8e596674b0dd4fdf8de1b2ad3bb"
TRANSLATION = (1, 1, -2, 2)  # board #2914: (zeta, zeta, zeta^-2, zeta^2) as exponents of zeta = exp(2 pi i/16)
ZETA_ORDER = 16
VOXEL_SMITH_ROWS = ((1, -1, -1, -1), (1, -1, -1, 2), (1, -1, -1, 6), (1, -1, 3, 0), (1, 1, -1, -1))  # board #3310 (D42)
VOXEL_SMITH_KERNEL = (4, -7, 3, 0, 0)  # the primitive relation of D39
PULSAR_DUAL_FACE = frozenset(
    {(-4, -2, 0, -1), (-3, -1, -2, 1), (-2, -1, 0, 0), (-1, -1, 2, -1), (0, 0, 0, 1)}
)  # board #4013 (D44): the M-side dual face of the edge conv(v99, v82), with the interior point (-2, -1, 0, 0)


def _det(rows):
    n = len(rows)
    if n == 1:
        return rows[0][0]
    return sum((-1) ** j * rows[0][j] * _det([row[:j] + row[j + 1:] for row in rows[1:]]) for j in range(n))


def _vecmat(v, a):
    return tuple(sum(v[i] * a[i][j] for i in range(len(a))) for j in range(len(a[0])))


def _transpose(a):
    return tuple(tuple(row[j] for row in a) for j in range(len(a[0])))


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def _ints(rows):
    return tuple(tuple(int(x) for x in row) for row in rows)


def _cones(fan):
    return tuple(_ints(cone) for cone in fan["maximal_cones_by_ray_coordinates_M"])


def _active(fan):
    return frozenset(tuple(int(x) for x in ray) for ray in fan["active_rays_M"])


def _pseudomanifold(cones):
    """True when every triangle lies in exactly two cones, on 8 vertices, with Euler characteristic 0."""
    triangles = {}
    for cone in cones:
        for tri in itertools.combinations(sorted(cone), 3):
            triangles[tri] = triangles.get(tri, 0) + 1
    edges = {e for cone in cones for e in itertools.combinations(sorted(cone), 2)}
    vertices = {v for cone in cones for v in cone}
    chi = len(vertices) - len(edges) + len(triangles) - len(cones)
    return set(triangles.values()) == {2} and chi == 0 and len(vertices) == 8


def _matmul(a, b):
    return tuple(tuple(sum(a[i][k] * b[k][j] for k in range(len(b))) for j in range(len(b[0]))) for i in range(len(a)))


def _dual_action(T, w):
    """The action of the exchange on N: w -> T w (column), that is w @ T^T for row vectors."""
    return tuple(sum(T[i][j] * w[j] for j in range(4)) for i in range(4))


def _solve(rows, rhs):
    """Solve a square system exactly over the rationals (Gauss-Jordan); None when the rows are dependent."""
    n = len(rows)
    aug = [[Fraction(x) for x in row] + [Fraction(b)] for row, b in zip(rows, rhs)]
    for col in range(n):
        pivot = next((r for r in range(col, n) if aug[r][col] != 0), None)
        if pivot is None:
            return None
        aug[col], aug[pivot] = aug[pivot], aug[col]
        for r in range(n):
            if r != col and aug[r][col] != 0:
                factor = aug[r][col] / aug[col][col]
                aug[r] = [a - factor * b for a, b in zip(aug[r], aug[col])]
    return tuple(aug[i][n] / aug[i][i] for i in range(n))


def _vertices(active):
    """Vertices of {w : <v, w> >= -1 for v in active} in R^4. Each vertex solves four tight, independent constraints,
    so trying every four of the active rays finds all of them."""
    found = set()
    for subset in itertools.combinations(sorted(active), 4):
        w = _solve(subset, [-1, -1, -1, -1])
        if w is not None and all(_dot(v, w) >= -1 for v in active):
            found.add(w)
    return found


def _box(points):
    """Integer bounding box of a finite set of rational points; the origin box when the set is empty."""
    if not points:
        return [0] * 4, [0] * 4
    lo = [math.floor(min(p[i] for p in points)) for i in range(4)]
    hi = [math.ceil(max(p[i] for p in points)) for i in range(4)]
    return lo, hi


def _lattice_points(active, lo, hi):
    """The integer points w in the box [lo, hi] with <v, w> >= -1 for every active ray v."""
    return [w for w in itertools.product(*(range(lo[i], hi[i] + 1) for i in range(4)))
            if all(_dot(v, w) >= -1 for v in active)]


def _monomials(points, stratum):
    """The points w with <w, v> = -1 for every ray v of the stratum: the monomials that survive on its orbit."""
    return [w for w in points if all(_dot(w, v) == -1 for v in stratum)]


def _strata(cones, wall):
    """The cones of a fan that contain the wall: the wall itself and every face of a maximal cone that contains it."""
    wall = frozenset(wall)
    out = {wall}
    for cone in cones:
        cone = frozenset(cone)
        if wall <= cone:
            for k in range(len(wall), len(cone) + 1):
                out |= {frozenset(face) for face in itertools.combinations(sorted(cone), k) if wall <= set(face)}
    return out


def _normal_degree(w, rays):
    """Total normal degree of the monomial w along the stratum with these rays: the sum over the rays of 1 + <w, v>.

    Each term is at least 0 on the anticanonical polytope, and the sum is the order to which a section with monomial w
    vanishes along the orbit of the stratum."""
    return sum(1 + _dot(w, v) for v in rays)


def _lowest_degree(monomials, rays):
    """The smallest total normal degree of the monomials along a stratum; None when there are no monomials."""
    return min((_normal_degree(w, rays) for w in monomials), default=None)


def _unimodular_pair(a, b):
    """True when a 2 x 2 minor of the rows a and b is +-1, so the cone they span is smooth."""
    return any(abs(a[i] * b[j] - a[j] * b[i]) == 1 for i, j in itertools.combinations(range(4), 2))


def _pair_k(w):
    """The exponent k = w0 + w1 - 2 w2 + 2 w3 of the exchange: w - T w = (0, 0, 0, k), so the pair is a power of t."""
    return w[0] + w[1] - 2 * w[2] + 2 * w[3]


def _chart_exponents(w, rays):
    """The exponents of the monomial w in the smooth chart of a cone: 1 + <w, v> for each of its rays v, in order."""
    return tuple(1 + _dot(w, v) for v in rays)


def _faces(cones):
    """Every face of the given cones, the zero cone included: the toric orbits of a fan, the zero cone giving the dense torus."""
    out = {frozenset()}
    for cone in cones:
        for k in range(1, len(cone) + 1):
            out |= {frozenset(face) for face in itertools.combinations(sorted(cone), k)}
    return out


def _saturated(cone):
    """True when the rays of the cone generate a saturated sublattice: the gcd of their maximal minors is 1.

    The active rays are primitive (each has an entry +-1, as a test checks), so the chart of the cone is a quotient of
    C^k by a group whose order is that gcd, times a torus, and the group has no pseudo-reflections. The toric orbit of the
    cone is therefore singular exactly when the cone is not saturated."""
    rows = [list(v) for v in sorted(cone)]
    k = len(rows)
    if k == 0:
        return True
    g = 0
    for cols in itertools.combinations(range(4), k):
        g = math.gcd(g, abs(_det([[row[c] for c in cols] for row in rows])))
    return g == 1


def _rank(rows):
    """The rank of a matrix over the rationals, by exact Gauss-Jordan elimination."""
    rows = [[Fraction(x) for x in row] for row in rows]
    rank = 0
    for col in range(len(rows[0]) if rows else 0):
        pivot = next((r for r in range(rank, len(rows)) if rows[r][col] != 0), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        for r in range(len(rows)):
            if r != rank and rows[r][col] != 0:
                factor = rows[r][col] / rows[rank][col]
                rows[r] = [a - factor * b for a, b in zip(rows[r], rows[rank])]
        rank += 1
    return rank


def _affine_rank(points):
    """The affine rank of a set of points, the rank of the rows (p, 1). It equals the number of points exactly when they
    are affinely independent."""
    return _rank([list(p) + [1] for p in points])


def _minors_gcd(rows, size):
    """The gcd of all size x size minors of the rows. The gcds for sizes 1, 2 and 3 are d1, d1 d2 and d1 d2 d3 for the
    invariant factors d_i, so all three equal 1 exactly when the rows generate a saturated lattice."""
    g = 0
    for chosen in itertools.combinations(rows, size):
        for cols in itertools.combinations(range(4), size):
            g = math.gcd(g, abs(_det([[row[c] for c in cols] for row in chosen])))
    return g


def _invariant_factors(matrix):
    """The nonzero invariant factors of an integer matrix, from its determinantal divisors: d_k is the gcd of the k x k
    minors and the k-th factor is d_k / d_(k-1). The factors stop at the rank."""
    factors, previous = [], 1
    for size in range(1, min(len(matrix), len(matrix[0])) + 1):
        divisor = 0
        for rows in itertools.combinations(range(len(matrix)), size):
            for cols in itertools.combinations(range(len(matrix[0])), size):
                divisor = math.gcd(divisor, abs(_det([[matrix[r][c] for c in cols] for r in rows])))
        if divisor == 0:
            break
        factors.append(divisor // previous)
        previous = divisor
    return tuple(factors)


def _first_order_ray(orbit, monomials):
    """The index of a ray of the orbit that carries exactly one monomial whose exponent is the unit vector of that ray, a
    monomial of normal degree 1 whose derivative does not vanish on the orbit. None when no ray does."""
    rays = sorted(orbit)
    exponents = [tuple(1 + _dot(w, v) for v in rays) for w in monomials]
    for j in range(len(rays)):
        unit = tuple(1 if i == j else 0 for i in range(len(rays)))
        if sum(1 for e in exponents if e == unit) == 1:
            return j
    return None


def replay_objects(export, bridge, handoff):
    """Run the fan-level checks on parsed objects; returns (name, passed, detail) triples."""
    results = []

    def check(name, passed, detail=""):
        results.append((name, bool(passed), detail))

    frame = export["frame_map"]
    U = _ints(frame["matrix_U"])
    check("export schema and source commit are the pinned ones",
          export.get("schema") == SCHEMA and export.get("source_commit") == SOURCE_COMMIT)
    check("frame map is the lane's pinned bridge U", U == _ints(bridge["sl4z_matrix_U"]))
    check("frame map has det U = 1", _det(U) == 1 and int(frame["det_U"]) == 1, _det(U))
    check("frame map convention is v_target = v_source @ U",
          frame["source_to_target"] == "row vectors v_target = v_source @ U")

    src, tgt = export["source_mirror_fan"], export["target_mirror_fan"]
    src_cones, tgt_cones = _cones(src), _cones(tgt)
    src_active, tgt_active = _active(src), _active(tgt)
    check("cone counts are 15 (source) and 16 (target), as stated",
          (len(src_cones), len(tgt_cones)) == (15, 16)
          and (int(src["maximal_cone_count"]), int(tgt["maximal_cone_count"])) == (15, 16),
          (len(src_cones), len(tgt_cones)))
    check("each fan has 8 active rays", len(src_active) == 8 and len(tgt_active) == 8,
          (len(src_active), len(tgt_active)))
    check("target active rays are the pinned eight", tgt_active == ACTIVE_TARGET)
    check("the ninth boundary point (-1, 0, 0, 0) is not a fan ray",
          FACET_POINT not in src_active and FACET_POINT not in tgt_active)
    check("cones are four distinct rays and no cone repeats",
          all(len(set(c)) == 4 for c in src_cones + tgt_cones)
          and len({frozenset(c) for c in src_cones}) == 15
          and len({frozenset(c) for c in tgt_cones}) == 16)
    check("cone rays are active rays of their own fan, and together they are all of them",
          all(set(c) <= src_active for c in src_cones) and all(set(c) <= tgt_active for c in tgt_cones)
          and set().union(*src_cones) == src_active and set().union(*tgt_cones) == tgt_active)

    vol_src = sum(abs(_det(c)) for c in src_cones)
    vol_tgt = sum(abs(_det(c)) for c in tgt_cones)
    check("normalized volume is 34 on both sides, computed and exported",
          (vol_src, vol_tgt) == (34, 34) and (int(src["normalized_volume"]), int(tgt["normalized_volume"])) == (34, 34),
          (vol_src, vol_tgt))

    cand = next(c for c in handoff["candidates"] if c["polytope_id"] == TARGET)
    prim = _ints(cand["primal_vertices"])
    prim_src = tuple(_vecmat(p, _transpose(U)) for p in prim)
    check("target active rays lie on the boundary of conv(dual_vertices_M)",
          all(min(_dot(p, r) for p in prim) == -1 for r in tgt_active))
    check("source active rays lie on the boundary of the pulled-back source polytope",
          all(min(_dot(p, r) for p in prim_src) == -1 for r in src_active))
    check("source active rays map onto the target active rays under U",
          {_vecmat(r, U) for r in src_active} == set(tgt_active))

    mapped = {frozenset(_vecmat(r, U) for r in c) for c in src_cones}
    target = {frozenset(c) for c in tgt_cones}
    shared, src_only, tgt_only = mapped & target, mapped - target, target - mapped
    check("13 shared maximal cones under U", len(shared) == 13, len(shared))
    check("2 source-only and 3 target-only cones", (len(src_only), len(tgt_only)) == (2, 3),
          (len(src_only), len(tgt_only)))

    cmp = export["comparison_in_target_M_frame"]
    check("exported shared, source-only and target-only lists equal the computed sets",
          {frozenset(_ints(c)) for c in cmp["shared_maximal_cones"]} == shared
          and {frozenset(_ints(c)) for c in cmp["source_only_cones"]} == src_only
          and {frozenset(_ints(c)) for c in cmp["target_only_cones"]} == tgt_only)
    vol_src_only = sum(abs(_det(tuple(c))) for c in src_only)
    vol_tgt_only = sum(abs(_det(tuple(c))) for c in tgt_only)
    check("replaced cones have volume 5 on each side, as exported",
          (vol_src_only, vol_tgt_only) == (5, 5) and int(cmp["local_volume_each_side"]) == 5,
          (vol_src_only, vol_tgt_only))

    rays = tuple(tuple(int(x) for x in r) for r in cmp["circuit_rays_sorted"])
    w = tuple(int(x) for x in cmp["primitive_affine_circuit_weights"])
    check("circuit rays are the pinned five, and the weights are (1, -2, -2, 4, -1)",
          rays == CIRCUIT_RAYS and w == WEIGHTS)
    relation = [sum(w[i] * rays[i][k] for i in range(5)) for k in range(4)]
    check("affine relation: sum w_i v_i = 0 with sum w = 0", relation == [0, 0, 0, 0] and sum(w) == 0, relation)
    replaced = src_only | tgt_only
    check("replaced cones use only the five circuit rays and together cover them",
          all(set(c) <= set(CIRCUIT_RAYS) for c in replaced) and set().union(*replaced) == set(CIRCUIT_RAYS))

    check("source cones form a closed pseudomanifold with Euler characteristic 0", _pseudomanifold(src_cones))
    check("target cones form a closed pseudomanifold with Euler characteristic 0", _pseudomanifold(tgt_cones))

    wall_src = frozenset.intersection(*src_only) if src_only else frozenset()
    wall_tgt = frozenset.intersection(*tgt_only) if tgt_only else frozenset()
    strata_src = _strata(mapped, wall_src)
    strata_tgt = _strata(target, wall_tgt)
    exceptional = strata_src | strata_tgt
    check("exceptional strata: the walls are a triangle and an edge, complementary in the circuit, with 3 + 7 = 10 strata",
          len(wall_src) == 3 and len(wall_tgt) == 2 and (wall_src | wall_tgt) == set(CIRCUIT_RAYS)
          and not (wall_src & wall_tgt) and len(strata_src) == 3 and len(strata_tgt) == 7 and len(exceptional) == 10,
          (len(strata_src), len(strata_tgt), len(exceptional)))

    vertices = _vertices(tgt_active)
    check("the anticanonical polytope of the target active rays has the pinned primal vertices as its vertices",
          vertices == {tuple(Fraction(x) for x in p) for p in prim}, len(vertices))
    points = _lattice_points(tgt_active, *_box(vertices))
    check("the anticanonical polytope has 100 lattice points, the origin among them",
          len(points) == ANTICANONICAL_POINTS and (0, 0, 0, 0) in points, len(points))
    hits = sum(1 for tau in exceptional if _monomials(points, tau) == [STRATUM_MONOMIAL])
    check("each exceptional stratum has the single anticanonical monomial (1, -1, -1, -1)",
          bool(exceptional) and hits == len(exceptional), f"{hits}/{len(exceptional)}")
    check("(1, -1, -1, -1) is -1 on each of the five circuit rays",
          all(_dot(STRATUM_MONOMIAL, v) == -1 for v in CIRCUIT_RAYS))

    T = _ints(EXCHANGE)
    # With d = -1 in the last row, T^2 = I for any first three entries of that row, and det T = d. The cone check
    # below is what pins those three entries to the exchange voxel reports.
    check("the exchange T is an involution with det -1 (T^2 = I, det T = -1)",
          _matmul(T, T) == IDENTITY4 and _det(T) == -1, _det(T))
    moved_tgt = sum(1 for c in target if frozenset(_vecmat(r, T) for r in c) in target)
    moved_src = sum(1 for c in mapped if frozenset(_vecmat(r, T) for r in c) in mapped)
    check("the exchange maps the 16 target cones and the 15 mapped source cones (U T U^-1) onto themselves: 31 of 31",
          (moved_tgt, moved_src) == (16, 15) and len(target) == 16 and len(mapped) == 15, (moved_tgt, moved_src))
    permuted = all(frozenset(_vecmat(r, T) for r in s) in exceptional for s in exceptional)
    dual_w0 = _dual_action(T, STRATUM_MONOMIAL)
    check("the exchange permutes the 10 exceptional strata and fixes the stratum monomial (dual action T w)",
          permuted and len(exceptional) == 10 and dual_w0 == STRATUM_MONOMIAL, dual_w0)

    images = [_dual_action(T, w) for w in points]
    point_set = set(points)
    fixed = sum(1 for w, image in zip(points, images) if image == w)
    check("the exchange fixes 18 of the 100 monomials and swaps the other 82 in 41 pairs, so the even and odd coefficient spaces have dimensions 59 and 41",
          all(image in point_set for image in images)
          and all(_dual_action(T, image) == w for w, image in zip(points, images))
          and fixed == 18 and len(points) - fixed == 82,
          (fixed, (len(points) - fixed) // 2))

    # Odd family (board #2186; D33). Odd sections are supported on the exchanged monomials, the ones that T moves.
    exchanged = [w for w, image in zip(points, images) if image != w]
    edge = (CIRCUIT_RAYS[0], CIRCUIT_RAYS[3])
    check("the target wall {v0, v3} is a smooth cone: a 2 x 2 minor of its two rays is +-1",
          wall_tgt == frozenset(edge) and _unimodular_pair(*edge))
    target_orders = [_lowest_degree(exchanged, tau) for tau in strata_tgt]
    check("the exchanged monomials have total normal degree at least 2 on each of the 7 target strata, so no odd section has a first-order term there",
          bool(exchanged) and len(target_orders) == 7 and all(o is not None and o >= 2 for o in target_orders),
          target_orders)
    edge_low = _lowest_degree(exchanged, wall_tgt)
    at_two = [w for w in exchanged if _normal_degree(w, wall_tgt) == 2]
    pattern = Counter((1 + _dot(w, edge[0]), 1 + _dot(w, edge[1])) for w in at_two)
    check("on the target wall the exchanged monomials have smallest normal degree 2, with 4 at exponents (1, 1) and 2 at (2, 0)",
          edge_low == 2 and dict(pattern) == {(1, 1): 4, (2, 0): 2}, (edge_low, dict(pattern)))
    source_orders = [_lowest_degree(exchanged, tau) for tau in strata_src]
    check("on the source strata the exchanged monomials have smallest normal degrees 1, 3 and 1",
          bool(exchanged) and None not in source_orders and sorted(source_orders) == [1, 1, 3], source_orders)
    even_degrees = [_normal_degree(STRATUM_MONOMIAL, tau) for tau in exceptional]
    check("the even surviving monomial (1, -1, -1, -1) has normal degree 0 on each exceptional stratum",
          bool(exceptional) and all(d == 0 for d in even_degrees), even_degrees)

    # Global components and chart (boards #2261 and #2291; D34). T fixes v0 and v3, swaps v1 and v2, and each exchanged
    # pair (w, Tw) differs by (0, 0, 0, k).
    ray_minima = [min((1 + _dot(w, rho) for w in exchanged), default=None) for rho in sorted(tgt_active)]
    check("the exchanged monomials have minimum toric vanishing order 1 on v0 = (-2, -1, 0, 0) and 0 on each of the other seven active rays",
          bool(exchanged) and ray_minima == [1 if rho == CIRCUIT_RAYS[0] else 0 for rho in sorted(tgt_active)],
          ray_minima)
    ks = [_pair_k(w) for w in exchanged]
    pair_form = all(tuple(x - y for x, y in zip(w, _dual_action(T, w))) == (0, 0, 0, _pair_k(w)) for w in exchanged)
    check("each exchanged pair differs by (0, 0, 0, k) with k = w0 + w1 - 2 w2 + 2 w3 nonzero and k(Tw) = -k(w), so every odd basis section is divisible by t - 1 with t = chi(0, 0, 0, 1)",
          bool(exchanged) and pair_form and all(k != 0 for k in ks)
          and all(_pair_k(_dual_action(T, w)) == -_pair_k(w) for w in exchanged),
          sorted(Counter(abs(k) for k in ks).items()))
    unit_pairs = sum(1 for k in ks if abs(k) == 1) // 2
    check("12 of the 41 exchanged pairs have |k| = 1", len(exchanged) == 82 and unit_pairs == 12, unit_pairs)
    chart_exp = {w: _chart_exponents(w, CHART_RAYS) for w in exchanged}
    min_x = min((e[0] for e in chart_exp.values()), default=None)
    min_y = min((e[1] for e in chart_exp.values()), default=None)
    chart_det = _det(CHART_RAYS)
    swaps = all(_chart_exponents(_dual_action(T, w), CHART_RAYS) == (e[0], e[1], e[3], e[2])
                for w, e in chart_exp.items())
    check("on the unimodular target cone {v0, v3, v1, v2} with chart coordinates (x, y, z, w) on (v0, v3, v1, v2), the exchanged monomials have minimum x-exponent 1, minimum y-exponent 0 and unequal z and w exponents, and T swaps z and w, so every odd basis section is divisible by x (z - w)",
          bool(exchanged) and frozenset(CHART_RAYS) in target and abs(chart_det) == 1 and min_x == 1 and min_y == 0
          and all(e[2] != e[3] for e in chart_exp.values()) and swaps,
          (chart_det, min_x, min_y))
    degree_three = sorted(e for e in chart_exp.values() if sum(e) == 3)
    check("the exchanged monomials of chart degree 3 are exactly the two pairs (1, 1, 1, 0) with (1, 1, 0, 1) and (2, 0, 1, 0) with (2, 0, 0, 1)",
          degree_three == [(1, 1, 0, 1), (1, 1, 1, 0), (2, 0, 0, 1), (2, 0, 1, 0)], degree_three)

    # Even family, orbit by orbit (board #2320; D35). A surviving monomial of the orbit of tau is a w with <w, v> = -1 on
    # every ray of tau. The dense torus is the zero cone, on which all 100 monomials survive.
    src_orbits, tgt_orbits = _faces(mapped), _faces(target)
    surviving = {tau: _monomials(points, tau) for tau in src_orbits | tgt_orbits}
    partner = dict(zip(points, images))
    fixed_points = {w for w in points if partner[w] == w}

    def fixed_on(tau):
        return any(w in fixed_points for w in surviving[tau])

    def single_pairs_on(tau):
        live = surviving[tau]
        return bool(live) and all(w not in fixed_points and partner[w] not in live for w in live)

    def nonzero_dims(orbits):
        return sorted(Counter(len(tau) for tau in orbits if tau).items())

    check("the toric orbits are 77 on the source fan and 81 on the target fan, zero cone included, with nonzero cones of dimensions 1 to 4 numbering 8, 23, 30, 15 and 8, 24, 32, 16",
          len(src_orbits) == 77 and len(tgt_orbits) == 81
          and nonzero_dims(src_orbits) == [(1, 8), (2, 23), (3, 30), (4, 15)]
          and nonzero_dims(tgt_orbits) == [(1, 8), (2, 24), (3, 32), (4, 16)],
          (len(src_orbits), len(tgt_orbits)))
    check("every toric orbit of both fans carries a surviving monomial, so the even family has no base point on any orbit",
          all(surviving[tau] for tau in src_orbits) and all(surviving[tau] for tau in tgt_orbits))
    src_fixed = sum(1 for tau in src_orbits if fixed_on(tau))
    tgt_fixed = sum(1 for tau in tgt_orbits if fixed_on(tau))
    check("71 of the 77 source orbits and 75 of the 81 target orbits carry a fixed surviving monomial, which restricts to that monomial",
          (src_fixed, tgt_fixed) == (71, 75), (src_fixed, tgt_fixed))
    src_rest = [tau for tau in src_orbits if not fixed_on(tau)]
    tgt_rest = [tau for tau in tgt_orbits if not fixed_on(tau)]
    check("the remaining 6 source and 6 target orbits have only exchanged surviving monomials, each with a partner that does not survive, so each even section w + Tw restricts to the single monomial w",
          len(src_rest) == 6 and len(tgt_rest) == 6 and all(single_pairs_on(tau) for tau in src_rest + tgt_rest),
          (len(src_rest), len(tgt_rest)))
    singular_src = [tau for tau in src_orbits if tau and not _saturated(tau)]
    singular_tgt = [tau for tau in tgt_orbits if tau and not _saturated(tau)]
    singular = singular_src + singular_tgt
    check("the singular orbits, those of nonsaturated cones, number 16 on the source fan (dimensions 2, 3, 4: 1, 4, 11) and 18 on the target fan (1, 5, 12)",
          nonzero_dims(singular_src) == [(2, 1), (3, 4), (4, 11)] and nonzero_dims(singular_tgt) == [(2, 1), (3, 5), (4, 12)],
          (len(singular_src), len(singular_tgt)))
    check("each singular orbit has exactly one surviving monomial, so its even section is a single monomial with a nonzero coefficient",
          bool(singular) and all(len(surviving[tau]) == 1 for tau in singular),
          sorted(Counter(len(surviving[tau]) for tau in singular).items()))
    singular_monomials = {w for tau in singular for w in surviving[tau]}
    check("the surviving monomials on the singular orbits are five: three fixed, (1, -1, -1, -1), (-1, 3, 0, -1) and (-1, -1, 6, 7), and one exchanged pair, (-1, -1, 2, -1) with (-1, -1, 2, 7), so four independent even coefficients",
          singular_monomials == {(1, -1, -1, -1), (-1, 3, 0, -1), (-1, -1, 6, 7), (-1, -1, 2, -1), (-1, -1, 2, 7)}
          and sum(1 for w in singular_monomials if w in fixed_points) == 3
          and partner.get((-1, -1, 2, -1)) == (-1, -1, 2, 7),
          sorted(singular_monomials))

    # Odd residual lattice (board #2338; D36). Dividing the odd pair of a monomial w with k(w) = -1 by (1 - t) chi^p0 leaves
    # chi^(w - p0). The gap-two pair with k(w) = -2 gives q = w - p0, with k(q) = -1, and the exponent sum q + Tq.
    residual = [tuple(a - b for a, b in zip(w, RESIDUAL_BASE)) for w in points if _pair_k(w) == -1]
    check("the 12 gap-one monomials with k = -1 give residual exponents w - p0 in the fixed lattice k = 0, for p0 = (-1, 0, -1, -1)",
          len(residual) == 12 and all(_pair_k(r) == 0 for r in residual), len(residual))
    invariant_factors = (_minors_gcd(residual, 1), _minors_gcd(residual, 2), _minors_gcd(residual, 3))
    check("the 12 residual exponents generate the saturated fixed lattice: their invariant factors are 1, 1, 1",
          invariant_factors == (1, 1, 1), invariant_factors)
    gap_two = (-1, -1, -1, -1)
    q = tuple(a - b for a, b in zip(gap_two, RESIDUAL_BASE))
    q_pair = tuple(a + b for a, b in zip(q, _dual_action(T, q)))
    check("the gap-two pair (-1, -1, -1, -1) and (-1, -1, -1, 1) gives q = (0, -1, 0, 0), and q + Tq = (0, -2, 0, 1) lies in the fixed lattice",
          _pair_k(gap_two) == -2 and _dual_action(T, gap_two) == (-1, -1, -1, 1) and q == (0, -1, 0, 0)
          and q_pair == (0, -2, 0, 1) and _pair_k(q_pair) == 0,
          q_pair)

    # Six-monomial section (boards #2320, #2353 and #2364; D36). Its surviving monomials decide which orbits it vanishes on,
    # the affine supports, and the first-order terms along the orbits where it vanishes.
    union = src_orbits | tgt_orbits
    check("the toric orbits of the two fans, zero cone counted once, number 84 in all",
          len(union) == 84, len(union))
    zero5 = [tau for tau in union if not (set(surviving[tau]) & SECTION_FIVE)]
    zero6 = [tau for tau in union if not (set(surviving[tau]) & SECTION_SIX)]
    check("the five-monomial section vanishes on 7 orbits; adding (-1, -1, -1, 0) leaves 5, two of dimension 3 and three of dimension 4",
          len(zero5) == 7 and sorted(Counter(len(tau) for tau in zero6).items()) == [(3, 2), (4, 3)],
          (len(zero5), len(zero6)))
    first_order = [_first_order_ray(tau, SECTION_SIX) for tau in zero6]
    check("each of the 5 orbits where the six-monomial section vanishes is smooth and carries a normal ray with exactly one first-order monomial, so the section is smooth along it",
          all(_saturated(tau) for tau in zero6) and all(j is not None for j in first_order), len(first_order))
    support = {tau: [w for w in SECTION_SIX if w in set(surviving[tau])] for tau in union}
    live = [tau for tau in union if support[tau]]
    independent = [tau for tau in live if _affine_rank(support[tau]) == len(support[tau])]
    dependent = [tau for tau in live if _affine_rank(support[tau]) < len(support[tau])]
    check("of the 79 orbits with a surviving monomial of the six-monomial section, 75 have affinely independent supports, which excludes critical points on the orbit",
          (len(live), len(independent), len(dependent)) == (79, 75, 4), (len(live), len(independent), len(dependent)))

    def circuit_relation(monomials):
        lam = [SIX_CIRCUIT.get(w, 0) for w in monomials]
        return (set(SIX_CIRCUIT) <= set(monomials) and sum(lam) == 0
                and all(sum(c * w[i] for c, w in zip(lam, monomials)) == 0 for i in range(4)))

    check("the four dependent supports each have one affine relation: the 2-cone's is (8, -7, -7, 6) on (-1, -1, -1, 0), (-1, -1, 2, -1), (-1, -1, 2, 7), (-1, -1, 6, 7), and the zero cone and the two rays carry the same relation with zero coefficients on the extra fixed monomials",
          sorted(len(tau) for tau in dependent) == [0, 1, 1, 2]
          and all(len(support[tau]) - _affine_rank(support[tau]) == 1 and circuit_relation(support[tau])
                  for tau in dependent),
          sorted(len(tau) for tau in dependent))
    circuit_number = Fraction(8 ** 8 * 6 ** 6, 7 ** 14)
    check("the circuit number 8^8 6^6 / 7^14 equals 782757789696 / 678223072849, which is not 1",
          circuit_number == Fraction(782757789696, 678223072849) and circuit_number != 1, str(circuit_number))
    return results


def _gcd_index(rays):
    """The index of the lattice spanned by the rays in its saturation: the gcd of their maximal minors, 1 for the zero cone."""
    rows = sorted(rays)
    return 1 if not rows else _minors_gcd(rows, len(rows))


def replay_six_monomial(six, export):
    """Replay voxel's six-monomial even-mirror export (board #2476; D37) orbit by orbit against the lane's own cones,
    surviving monomials, cone minors and circuit. Returns (name, passed, detail) triples; every count is exact."""
    results = []

    def check(name, passed, detail=""):
        results.append((name, bool(passed), detail))

    T = _ints(EXCHANGE)
    U = _ints(export["frame_map"]["matrix_U"])
    mapped = {frozenset(_vecmat(r, U) for r in c) for c in _cones(export["source_mirror_fan"])}
    target = {frozenset(c) for c in _cones(export["target_mirror_fan"])}
    src_orbits, tgt_orbits = _faces(mapped), _faces(target)
    union = src_orbits | tgt_orbits

    orbits = six["orbit_checks"]
    support = tuple(tuple(int(x) for x in w) for w in six["support_in_common_frame"])
    cones = [frozenset(tuple(int(x) for x in r) for r in o["cone_rays_target_frame"]) for o in orbits]
    six_points = sorted(SECTION_SIX)

    check("the six-monomial export has the pinned schema and crosswalk digest, with 84 orbit entries",
          six.get("schema") == SIX_SCHEMA and six["crosswalk_source"]["sha256"] == EXPORT_SHA256 and len(orbits) == 84,
          len(orbits))
    check("its support is the six monomials of SECTION_SIX, and its unit witness has six coefficients equal to 1",
          frozenset(support) == SECTION_SIX and len(support) == 6
          and [int(c) for c in six["unit_witness_support_coefficients"]] == [1] * 6, len(support))
    i, j = (int(k) for k in six["coefficient_equality_on_exchanged_support_indices"])
    check("the coefficient-equality indices name an exchanged pair that T swaps",
          support[i] != support[j] and _dual_action(T, support[i]) == support[j]
          and _dual_action(T, support[j]) == support[i], (support[i], support[j]))
    check("the dual and mirror row actions are the transpose of T and T itself, in the lane's convention",
          _ints(six["dual_monomial_row_action"]) == _transpose(T) and _ints(six["mirror_ray_row_action"]) == T)
    phases_ok = all(
        set(o["phases"]) == (({"source"} if t in src_orbits else set()) | ({"target"} if t in tgt_orbits else set()))
        for o, t in zip(orbits, cones))
    check("the 84 exported cones are the lane's 84 toric orbits, each listed in the fans its phases name",
          len(set(cones)) == 84 and set(cones) == union and phases_ok, len(union))
    check("for each of the 84 orbits the exported surviving indices name exactly the six-monomial survivors",
          all({support[int(k)] for k in o["surviving_support_indices_zero_based"]} == set(_monomials(six_points, t))
              for o, t in zip(orbits, cones)),
          sum(1 for t in cones if _monomials(six_points, t)))
    indices = [_gcd_index(t) for t in cones]
    check("each exported saturation index is the gcd of the maximal minors of its cone, and 19 cones are singular",
          [int(o["saturation_index"]) for o in orbits] == indices and sum(1 for k in indices if k > 1) == 19,
          sorted(Counter(indices).items()))

    labels = Counter()
    label_ok = True
    for o, t in zip(orbits, cones):
        labels[o["check"]] += 1
        survivors = _monomials(six_points, t)
        if not survivors:
            expected = "unique_normal_linear_term"
        elif _affine_rank(survivors) == len(survivors):
            expected = "independent_affine_columns"
        elif any(int(c) == 0 for c in o.get("primitive_affine_relation", [])):
            expected = "relation_forces_zero_monomial_value"
        else:
            expected = "unit_coefficient_circuit_product_nonunit"
        label_ok = label_ok and o["check"] == expected
    exported_counts = {k: int(v) for k, v in six["unit_witness_smoothness_check_counts"].items()}
    check("each orbit carries the label its surviving monomials dictate, and the counts are 75, 3, 5 and 1",
          label_ok and dict(labels) == SIX_LABEL_COUNTS and exported_counts == SIX_LABEL_COUNTS, dict(labels))

    first = []
    for o in orbits:
        if o["check"] != "unique_normal_linear_term":
            continue
        rays = [tuple(int(x) for x in r) for r in o["cone_rays_target_frame"]]
        expo = tuple(int(x) for x in o["normal_linear_exponents"])
        w = support[int(o["support_index_zero_based"])]
        first.append(tuple(1 + _dot(w, r) for r in rays) == expo and sum(expo) == 1 and set(expo) <= {0, 1}
                     and sum(1 for u in six_points if tuple(1 + _dot(u, r) for r in rays) == expo) == 1
                     and not o["surviving_support_indices_zero_based"])
    check("each unique-first-order orbit names its one six-monomial with a unit normal exponent, and no survivor",
          len(first) == 5 and all(first), len(first))

    relations = []
    for o in orbits:
        if o["check"] not in ("relation_forces_zero_monomial_value", "unit_coefficient_circuit_product_nonunit"):
            continue
        idx = [int(k) for k in o["surviving_support_indices_zero_based"]]
        rel = [int(c) for c in o.get("primitive_affine_relation", [])]
        pts = [support[k] for k in idx]
        affine = sum(rel) == 0 and all(sum(c * w[m] for c, w in zip(rel, pts)) == 0 for m in range(4))
        relations.append(len(rel) == len(pts) and affine and math.gcd(*[abs(c) for c in rel]) == 1
                         and _affine_rank(pts) == len(pts) - 1)
    check("each dependent orbit's primitive affine relation is a one-dimensional integer relation on its survivors",
          len(relations) == 4 and all(relations), len(relations))

    two = [o for o in orbits if o["check"] == "unit_coefficient_circuit_product_nonunit"]
    circuit = Fraction(8 ** 8 * 6 ** 6, 7 ** 14)
    two_relation = {}
    if len(two) == 1:
        two_relation = {support[int(k)]: int(c) for k, c in
                        zip(two[0]["surviving_support_indices_zero_based"], two[0].get("primitive_affine_relation", []))}
    check("the 2-cone's relation is the circuit (8, -7, -7, 6) of D36, and its circuit product is 8^8 6^6 / 7^14, not 1",
          len(two) == 1 and two_relation == SIX_CIRCUIT and two[0].get("circuit_product") == "782757789696/678223072849"
          and circuit == Fraction(782757789696, 678223072849) and circuit != 1, str(circuit))

    disc = six["discriminant"]
    roles = disc["coefficient_roles"]
    a, c = int(roles["a"]), int(roles["c"])
    b = [int(k) for k in roles["b"]]
    spec = [int(x) for x in disc["critical_specialization"]["support_coefficients"]]
    check("the discriminant's a, b and c are the monomials (-1, -1, -1, 0), the exchanged pair and (-1, -1, 6, 7), under the stated condition",
          disc["condition"] == SIX_CONDITION and support[a] == (-1, -1, -1, 0) and support[c] == (-1, -1, 6, 7)
          and [support[k] for k in b] == [(-1, -1, 2, -1), (-1, -1, 2, 7)], [support[k] for k in (a, *b, c)])
    check("the critical specialization has a = 8, b = -7, c = 6 and unit coefficients elsewhere, and satisfies the condition",
          spec[:4] == [8, -7, -7, 6] and spec[4:] == [1, 1] and spec[b[0]] == spec[b[1]]
          and Fraction(spec[a] ** 8 * spec[c] ** 6, spec[b[0]] ** 14) == Fraction(782757789696, 678223072849), spec)

    crit_rays = [tuple(int(x) for x in r) for r in disc["cone_rays_target_frame"]]
    crit = frozenset(crit_rays)
    check("the critical 2-cone is one of the 84 orbits, and the discriminant's relation is that orbit's relation",
          crit in cones and orbits[cones.index(crit)].get("primitive_affine_relation") == disc["primitive_relation"]
          and [int(c) for c in disc["primitive_relation"]] == [8, -7, -7, 6], str(sorted(crit_rays)))
    exps = {str(k): [1 + _dot(support[k], r) for r in crit_rays] for k in (4, 5)}
    exported = {k: [int(x) for x in v] for k, v in disc["other_support_normal_exponents_on_cone"].items()}
    check("on the critical cone the other two monomials have normal exponents (4, 0) and (0, 2), as exported",
          exps == {"4": [4, 0], "5": [0, 2]} and exported == exps, exps)
    diffs = [tuple(support[k][m] - support[0][m] for m in range(4)) for k in (1, 2, 3)]
    minors = [abs(p[2] * q[3] - p[3] * q[2]) for p, q in itertools.combinations(diffs, 2)]
    check("the three character differences from (-1, -1, -1, 0) lie in the critical orbit's lattice and span index 4, as exported",
          all(_dot(d, r) == 0 for d in diffs for r in crit_rays) and math.gcd(*minors) == 4
          and int(disc["tangent_character_index"]) == 4, math.gcd(*minors))
    H = [[int(x) for x in row] for row in disc["log_hessian_normalized_at_monomial_values_relation"]]
    det = H[0][0] * H[1][1] - H[0][1] * H[1][0]
    check("the exported normalized log-Hessian has determinant -37632 (arithmetic on the exported matrix only)",
          det == int(disc["log_hessian_det"]) == -37632, det)
    unit = [int(x) for x in six["unit_witness_support_coefficients"]]
    unit_ratio = Fraction(unit[a] ** 8 * unit[c] ** 6, unit[b[0]] ** 14)
    check("the all-unit witness is off the discriminant: its ratio is 1, which differs from 782757789696/678223072849",
          unit_ratio == 1 and unit_ratio != Fraction(782757789696, 678223072849), str(unit_ratio))

    singular = [t for t in cones if _gcd_index(t) > 1]
    survivor_counts = Counter(len(_monomials(six_points, t)) for t in singular)
    check("each of the 19 singular cones carries exactly one six-monomial survivor, so the unit section restricts to a nonvanishing monomial there",
          len(singular) == 19 and survivor_counts == Counter({1: 19}), sorted(survivor_counts.items()))
    return results


def replay_sign_branches(six, translation=TRANSLATION):
    """Replay the exact part of voxel's sign-branch claim (board #2914; D39) on the pinned six-monomial export: the
    characters of the translation on the six monomials, the exchange's action on the translation's exponent, the circuit's
    invariance, the two specializations on the branches s = -K and s = +K of a^4 c^3 / b^7, the affine kernel of the five
    coefficient weights, and the commuting translations. The torus-isomorphism argument, the complete invariant as an orbit
    statement and the analytic type are not replayed. Returns (name, passed, detail) triples."""
    results = []

    def check(name, passed, detail=""):
        results.append((name, bool(passed), detail))

    T = _ints(EXCHANGE)
    transposed = _transpose(T)
    support = [tuple(int(x) for x in w) for w in six["support_in_common_frame"]]
    disc = six["discriminant"]
    roles = disc["coefficient_roles"]
    a, c = int(roles["a"]), int(roles["c"])
    b = [int(k) for k in roles["b"]]
    spec = [int(x) for x in disc["critical_specialization"]["support_coefficients"]]
    u = tuple(int(x) for x in translation)

    multipliers = []
    for w in support:
        residue = _dot(w, u) % ZETA_ORDER
        multipliers.append(1 if residue == 0 else (-1 if residue == ZETA_ORDER // 2 else None))
    check("the translation (zeta, zeta, zeta^-2, zeta^2), zeta = exp(2 pi i/16), multiplies the six monomials by "
          "(1, -1, -1, 1, 1, 1) in the export's order, so it sends the pair's coefficients to their negatives",
          multipliers == [1, -1, -1, 1, 1, 1] and [i for i, mu in enumerate(multipliers) if mu == -1] == b, multipliers)

    swapped = (_dual_action(T, support[b[0]]) == support[b[1]]
               and _dual_action(T, support[b[1]]) == support[b[0]])
    fixed = all(_dual_action(T, w) == w for i, w in enumerate(support) if i not in b)
    inverted = _dual_action(transposed, u) == tuple(-x for x in u)
    doubled = [(2 * x) % ZETA_ORDER for x in u]
    check("the exchange swaps the pair and fixes the other four monomials, its transpose inverts the translation "
          "(T^T u = -u), and 2u is not 0 mod 16, so conjugating the exchange by the translation changes it",
          swapped and fixed and inverted and any(doubled), doubled)

    mult_of = dict(zip(support, multipliers))
    sign = 1
    for w, weight in SIX_CIRCUIT.items():
        if mult_of.get(w) == -1 and weight % 2:
            sign = -sign
    check("the circuit (8, -7, -7, 6) has multiplier product +1 under the translation, so a^8 c^6 / (b1 b2)^7 and "
          "the discriminant condition are unchanged",
          sign == 1 and None not in multipliers and all(w in mult_of for w in SIX_CIRCUIT), sign)

    K = Fraction(8 ** 4 * 6 ** 3, 7 ** 7)
    value = Fraction(782757789696, 678223072849)

    def branch(sp):
        return Fraction(sp[a] ** 4 * sp[c] ** 3, sp[b[0]] ** 7)

    def discriminant(sp):
        return Fraction(sp[a] ** 8 * sp[c] ** 6, sp[b[0]] ** 14)

    translated = [mu * s if mu in (1, -1) else None for mu, s in zip(multipliers, spec)]
    check("the critical specialization (8, -7, -7, 6, 1, 1) and its translate (8, 7, 7, 6, 1, 1), in the export's order, "
          "lie on the sign branches s = -K and s = +K of a^4 c^3 / b^7 with K = 8^4 6^3 / 7^7, and share the "
          "discriminant value 782757789696/678223072849",
          spec == [8, -7, -7, 6, 1, 1] and spec[b[0]] == spec[b[1]] and None not in translated
          and translated == [8, 7, 7, 6, 1, 1] and branch(spec) == -K and branch(translated) == K
          and discriminant(spec) == discriminant(translated) == value and K * K == value, translated)

    summed = [support[b[0]][i] + support[b[1]][i] for i in range(4)]
    midpoint = tuple(x // 2 for x in summed)
    others = [w for i, w in enumerate(support) if i not in (a, c, b[0], b[1])]
    weights = [support[a], midpoint, support[c]] + others
    affine = [[w[i] for w in weights] for i in range(4)] + [[1] * len(weights)]
    rel = (4, -7, 3, 0, 0)
    kernel_ok = (all(x % 2 == 0 for x in summed) and len(weights) == 5 and sum(rel) == 0
                 and math.gcd(*[abs(x) for x in rel]) == 1
                 and all(sum(rel[j] * weights[j][i] for j in range(5)) == 0 for i in range(4))
                 and _rank(affine) == 4)
    factors = _invariant_factors(affine)
    check("the five coefficient weights (a, m, c, u1, u2), with m the midpoint of the exchanged pair, have affine kernel "
          "spanned by the primitive relation (4, -7, 3, 0, 0), so the invariant monomials are the powers of a^4 c^3 / b^7",
          kernel_ok, "invariant factors " + str(factors) + ", with the fourth coordinate kept; board #3310's (1, 1, 2, 4) "
          "drops that coordinate (D42)")

    commuting = [v for v in itertools.product(range(ZETA_ORDER), repeat=4)
                 if all((x - y) % ZETA_ORDER == 0 for x, y in zip(_dual_action(transposed, v), v))]
    check("the sixteenth-root translations that commute with the exchange are exactly those with fourth coordinate 1, "
          "that is fourth exponent 0 mod 16: 4096 of 65536",
          len(commuting) == ZETA_ORDER ** 3 and all(v[3] % ZETA_ORDER == 0 for v in commuting), len(commuting))
    return results


def replay_voxel_smith(six, rows=VOXEL_SMITH_ROWS, kernel=VOXEL_SMITH_KERNEL):
    """Replay voxel's Smith matrix on the commuting torus z_4 = 1 (board #3310; D42) against the pinned six-monomial export.
    The five rows are the first three exponents of a, b, c, u1 and u2, with the scaling weight 1 prepended; b1 and b2 give
    one row, because they agree on their first three exponents. The checks rebuild the rows from the export, reduce them by
    the first row, compute the invariant factors, verify the primitive relation and the rank, compare the rows with the D39
    affine matrix, and replay the six-monomial factors that the D39 reason states for the full torus. The step from the rank
    and the relation to the connected subtorus is cited from #3310; the orbit step is replayed in replay_orbit_substitution (D43).
    Returns (name, passed, detail) triples."""
    results = []

    def check(name, passed, detail=""):
        results.append((name, bool(passed), detail))

    support = [tuple(int(x) for x in w) for w in six["support_in_common_frame"]]
    roles = six["discriminant"]["coefficient_roles"]
    a, c = int(roles["a"]), int(roles["c"])
    b1, b2 = (int(k) for k in roles["b"])
    unit_1, unit_2 = (-1, 3, 0, -1), (1, -1, -1, -1)
    others = [w for i, w in enumerate(support) if i not in (a, c, b1, b2)]
    R = [tuple(r) for r in rows]
    matrix = [list(r) for r in R]

    check("the pair's first three exponents agree, and the export's other two monomials are (-1, 3, 0, -1) and (1, -1, -1, -1)",
          support[b1][:3] == support[b2][:3] and others == [unit_1, unit_2], others)
    chosen = [support[a], support[b1], support[c]] + others
    derived = [(1,) + w[:3] for w in chosen]
    check("the rows (1, first three exponents) of a, b, c, u1 and u2, computed from the export, are voxel's five rows of #3310",
          derived == list(R), derived)
    diff = [tuple(r[i] - R[0][i] for i in range(4)) for r in R[1:]]
    block = [d[1:] for d in diff]
    check("subtracting the first row from the other four leaves a unit scaling pivot and the block (0, 0, 3), (0, 0, 7), "
          "(0, 4, 1), (2, 0, 0)",
          R[0][0] == 1 and all(d[0] == 0 for d in diff) and block == [(0, 0, 3), (0, 0, 7), (0, 4, 1), (2, 0, 0)], block)
    factors = _invariant_factors(matrix)
    check("the invariant factors of voxel's 5 x 4 matrix are (1, 1, 2, 4)", factors == (1, 1, 2, 4), factors)
    relation_ok = (len(kernel) == 5 and all(sum(kernel[j] * R[j][i] for j in range(5)) == 0 for i in range(4))
                   and math.gcd(*[abs(x) for x in kernel]) == 1 and _rank(matrix) == 4)
    check("%s is a primitive relation among the five rows, and the rows have rank 4; the step to the connected subtorus "
          "is cited from #3310, not replayed" % (tuple(kernel),), relation_ok, _rank(matrix))
    summed = [support[b1][i] + support[b2][i] for i in range(4)]
    midpoint = tuple(x // 2 for x in summed)
    weights = [support[a], midpoint, support[c]] + others
    full = [[1] + list(w) for w in weights]
    check("the D39 affine matrix of (a, m, c, u1, u2) is voxel's matrix once its fourth coordinate is dropped, and with "
          "that coordinate kept its invariant factors are (1, 1, 1, 4)",
          all(x % 2 == 0 for x in summed) and [row[:4] for row in full] == matrix
          and _invariant_factors(full) == (1, 1, 1, 4), _invariant_factors(full))
    affine_six = _invariant_factors([[1] + list(w) for w in support])
    linear_six = _invariant_factors([list(w) for w in support])
    check("the six monomials have affine invariant factors (1, 1, 1, 4, 8) and linear factors (1, 1, 1, 8), as the D39 "
          "reason states", affine_six == (1, 1, 1, 4, 8) and linear_six == (1, 1, 1, 8), (affine_six, linear_six))
    return results


def replay_orbit_substitution(rows=VOXEL_SMITH_ROWS, relation=VOXEL_SMITH_KERNEL):
    """Replay voxel's direct substitution for the orbit step (board #3870; D43) on exponent vectors in the basis (A, B, C, U, V),
    where A, B, C, U and V are the target-over-source ratios of a, b, c, u1 and u2. A monomial equals 1 on the invariant surface
    when its exponent is an integer multiple k of the relation r, because it is then (A^4 B^-7 C^3)^k. The recipe sets
    z3 = A C / B^2, z1^2 = V / A, z2^4 = U / (A z3) and lambda = A z1 z2 z3, where lambda scales the polynomial, on the commuting
    torus z4 = 1. The checks confirm the identities for z3, reproduce the five ratios from the pinned rows, and count the finite
    stabilizer by enumerating 16th roots of unity; the enumeration places the kernel in the fourth roots of unity.
    Returns (name, passed, detail) triples."""
    rel = tuple(int(x) for x in relation)
    rows_ = [tuple(int(x) for x in row) for row in rows]
    results = []

    def check(name, passed, detail=""):
        results.append((name, bool(passed), detail))

    def unit(j):
        return tuple(Fraction(1 if i == j else 0) for i in range(5))

    def combine(*terms):
        out = [Fraction(0)] * 5
        for coeff, vec in terms:
            for i in range(5):
                out[i] += Fraction(coeff) * vec[i]
        return tuple(out)

    def multiple(vec, target):
        """The integer k with vec - target = k r, or None when no integer multiple of the relation matches."""
        diff = [vec[i] - target[i] for i in range(5)]
        k = Fraction(diff[0], rel[0])
        if k.denominator != 1 or any(diff[i] != k * rel[i] for i in range(5)):
            return None
        return int(k)

    z3 = combine((1, unit(0)), (-2, unit(1)), (1, unit(2)))
    z1 = combine((Fraction(1, 2), unit(4)), (Fraction(-1, 2), unit(0)))
    z2 = combine((Fraction(1, 4), unit(3)), (Fraction(-1, 4), unit(0)), (Fraction(-1, 4), z3))
    lam = combine((1, unit(0)), (1, z1), (1, z2), (1, z3))
    B_over_A = combine((1, unit(1)), (-1, unit(0)))
    C_over_A = combine((1, unit(2)), (-1, unit(0)))
    k_cube = multiple(combine((3, z3)), B_over_A)
    k_seventh = multiple(combine((7, z3)), C_over_A)
    check("the substitution z3 = A C / B^2 gives z3^3 = B/A and z3^7 = C/A modulo the relation (4, -7, 3, 0, 0), "
          "with multiples 1 and 2", k_cube == 1 and k_seventh == 2, (k_cube, k_seventh))
    ks = []
    for row, target in zip(rows_, [unit(j) for j in range(5)]):
        monomial = combine((1, lam), (row[1], z1), (row[2], z2), (row[3], z3))
        ks.append(multiple(monomial, target))
    roots_exact = (combine((2, z1)) == combine((1, unit(4)), (-1, unit(0)))
                   and combine((4, z2)) == combine((1, unit(3)), (-1, unit(0)), (-1, z3)))
    check("the roots z1^2 = V/A and z2^4 = U/(A z3), with lambda = A z1 z2 z3, reproduce the five ratios: exactly for "
          "a, u1 and u2, and modulo the relation for b and c", roots_exact and ks == [0, 1, 2, 0, 0], ks)
    kernel = [e for e in itertools.product(range(16), repeat=4)
              if all((e[0] + row[1] * e[1] + row[2] * e[2] + row[3] * e[3]) % 16 == 0 for row in rows_)]
    explicit = {((e1 + e2) % 16, e1, e2, 0) for e1 in (0, 8) for e2 in (0, 4, 8, 12)}
    check("the stabilizer of the all-ones coefficient point is the eight elements (z1 z2, z1, z2, 1), with z1 = +-1 and "
          "z2 in the fourth roots of unity, by enumeration over the 16th roots of unity",
          len(kernel) == 8 and set(kernel) == explicit, len(kernel))
    return results


K_CRITICAL = Fraction(8 ** 4 * 6 ** 3, 7 ** 7)  # board #3946's K = 8^4 6^3 / 7^7 (D45)
CRITICAL_POINTS = (  # ((a, b, c), exponents j of t = x^j, x = exp(2 pi i/8), that solve the orbit equations at (a, b, c))
    ((8, -7, 6), (0, 2, 4, 6)),  # I = -K: t = 1, i, -1, -i
    ((8, 7, 6), (1, 3, 5, 7)),  # I = +K: t a primitive eighth root
    ((Fraction(8, 7), 1, Fraction(-6, 7)), (0, 2, 4, 6)),  # I = -K
    ((Fraction(8, 7), 1, Fraction(6, 7)), (1, 3, 5, 7)),  # I = +K
    ((Fraction(24, 5), Fraction(-21, 5), Fraction(18, 5)), (0, 2, 4, 6)),  # (8, -7, 6) times 3/5: the same I
    ((1, 1, 1), ()),  # I = 1: off the discriminant locus, so no orbit
)


def _c8(r, e):
    """The normal form of r x^e in Q(x), x = exp(2 pi i/8) with x^4 = -1: the exponent is taken in 0..3 and the sign of x^4
    goes into r, so that distinct normal forms are distinct elements."""
    e %= 8
    if e >= 4:
        return (-Fraction(r), e - 4)
    return (Fraction(r), e)


def _c8_mul(p, q):
    return _c8(p[0] * q[0], p[1] + q[1])


def _c8_inv(p):
    return _c8(1 / p[0], -p[1])


def _c8_pow(p, n):
    out = _c8(1, 0)
    for _ in range(n):
        out = _c8_mul(out, p)
    return out


def _c8_galois(p, k):
    """The image of p under the automorphism x -> x^k of Q(x), for an odd k."""
    return _c8(p[0], p[1] * k)


def _zeta16_c8(e):
    """zeta^e as a normal form, with zeta = exp(2 pi i/16) and x = zeta^2; None when e is odd, since zeta is not in Q(x)."""
    e %= 16
    return _c8(1, e // 2) if e % 2 == 0 else None


def _critical_orbit(a, b, c):
    """The points of the critical orbit at (a, b, c), as (j, u, t) with t = x^j. The circuit's ratios u^3 = alpha t and
    u^4 = beta, with alpha = -7a/(8b) and beta = -6b/(7c), force u = (beta/alpha)/t, so the test runs over t alone."""
    alpha = Fraction(-7) * a / (8 * b)
    beta = Fraction(-6) * b / (7 * c)
    out = []
    for j in range(8):
        t = _c8(1, j)
        u = _c8_mul(_c8(beta / alpha, 0), _c8_inv(t))
        if _c8_pow(u, 3) == _c8_mul(_c8(alpha, 0), t) and _c8_pow(u, 4) == _c8(beta, 0):
            out.append((j, u, t))
    return out


def _galois_orbits(points):
    """Partition a set of points (u, t) of Q(x)^2 into the orbits of the automorphisms x -> x^k, k odd."""
    remaining = set(points)
    orbits = []
    while remaining:
        p = remaining.pop()
        orbit = {(_c8_galois(p[0], k), _c8_galois(p[1], k)) for k in (1, 3, 5, 7)}
        orbits.append(orbit)
        remaining -= orbit
    return orbits


def replay_critical_orbit(six, translation=TRANSLATION, points=CRITICAL_POINTS):
    """Replay the exact part of voxel's critical-point claim (board #3946; D45) and the exponent part of the sign-flip claim
    (board #3904; D45) on the pinned six-monomial export. The critical points are computed in Q(x), x = exp(2 pi i/8), as
    normal forms, so every comparison is exact. The circuit's ratios force u = (beta/alpha)/t, and the third ratio, of the
    two equal values -7 on the exchanged pair, gives t^8 = 1, so the eighth roots of unity are exhaustive. Eliminating u gives
    t^4 = beta^3/alpha^4 = -K/I. The sign flip is checked on exponents: under c_m -> c_m z^m, I is multiplied by
    z^(0, 0, 0, 28), the pair stays equal iff z4^8 = 1, and the u2/a ratio stays unchanged iff z1^2 = z4. Every admissible z1
    is a sixteenth root of unity with z4 = z1^2, so Q(z1) = Q(zeta16); no real rescaling flips I, since z4^28 >= 0 for real
    z4. The first two entries of points are the I = -K and I = +K specializations. Not replayed: the torus-isomorphism
    argument, the analytic type of the discriminant, and any rescaling outside the exponent conditions of #3904. Returns
    (name, passed, detail) triples."""
    results = []

    def check(name, passed, detail=""):
        results.append((name, bool(passed), detail))

    def pairing(w, e):
        return sum(w[i] * e[i] for i in range(4)) % 16

    def points_at(entry):
        a_, b_, c_ = (Fraction(v) for v in entry)
        return {(u, t) for _, u, t in _critical_orbit(a_, b_, c_)}

    support = [tuple(int(x) for x in w) for w in six["support_in_common_frame"]]
    roles = six["discriminant"]["coefficient_roles"]
    a, c = int(roles["a"]), int(roles["c"])
    b1, b2 = (int(k) for k in roles["b"])
    m1, m2, m3, m4 = support[a], support[b1], support[b2], support[c]
    u2 = (1, -1, -1, -1)
    weights_ok = (
        {m1, m2, m3, m4} == set(SIX_CIRCUIT) and len(SIX_CIRCUIT) == 4
        and m1 == (-1, -1, -1, 0) and m4 == (-1, -1, 6, 7) and {m2, m3} == {(-1, -1, 2, -1), (-1, -1, 2, 7)}
        and all(SIX_CIRCUIT[m] == w for m, w in ((m1, 8), (m2, -7), (m3, -7), (m4, 6)))
        and all(sum(w * m[i] for m, w in SIX_CIRCUIT.items()) == 0 for i in range(4))
        and sum(SIX_CIRCUIT.values()) == 0 and u2 in support)
    check("the export's a and c and exchanged pair b1, b2 carry the circuit values 8, -7, -7, 6 on (-1, -1, -1, 0), "
          "(-1, -1, 2, -1), (-1, -1, 2, 7) and (-1, -1, 6, 7), the affine relation of SIX_CIRCUIT holds, and u2 is a "
          "support monomial", weights_ok, (m1, m2, m3, m4))
    d21 = tuple(m2[i] - m1[i] for i in range(4))
    d43 = tuple(m4[i] - m3[i] for i in range(4))
    d32 = tuple(m3[i] - m2[i] for i in range(4))
    check("the three ratios of the circuit values are m2/m1 with exponent (0, 0, 3, -1) for u^3/t, m4/m3 with exponent "
          "(0, 0, 4, 0) for u^4, and m3/m2 with exponent (0, 0, 0, 8) for t^8 = 1, its values -7 agreeing and the even "
          "family taking equal b on the exchanged pair",
          (d21, d43, d32) == ((0, 0, 3, -1), (0, 0, 4, 0), (0, 0, 0, 8)) and SIX_CIRCUIT[m2] == SIX_CIRCUIT[m3],
          (d21, d43, d32))

    for entry, expected in points:
        a_, b_, c_ = (Fraction(v) for v in entry)
        exps = tuple(j for j, _, _ in _critical_orbit(a_, b_, c_))
        alpha, beta = Fraction(-7) * a_ / (8 * b_), Fraction(-6) * b_ / (7 * c_)
        identity = beta ** 3 / alpha ** 4 == -K_CRITICAL / (a_ ** 4 * c_ ** 3 / b_ ** 7)
        label = ", ".join(str(v) for v in entry)
        check(f"at (a, b, c) = ({label}): beta^3/alpha^4 = -K/I, and the exponents j of the eighth roots t = x^j that solve "
              f"u^3 = alpha t and u^4 = beta are {tuple(expected)}",
              identity and exps == tuple(expected), (exps, identity))

    minus = points_at(points[0][0])
    plus = points_at(points[1][0])
    minus_orbits = _galois_orbits(minus)
    plus_orbits = _galois_orbits(plus)
    rational = {p for p in minus if p[0][1] == 0 and p[1][1] == 0}
    quadratic = [o for o in minus_orbits if len(o) == 2]
    check("I = -K at (8, -7, 6): two rational points (t = 1, -1), one Galois orbit of size 2 over Q(i) (t = i, -i), and "
          "nothing else",
          sorted(len(o) for o in minus_orbits) == [1, 1, 2] and len(minus) == 4 and len(rational) == 2
          and set().union(*minus_orbits) == minus and bool(quadratic)
          and {p[1] for p in quadratic[0]} == {_c8(1, 2), _c8(1, 6)},
          sorted(len(o) for o in minus_orbits))
    real_plus = {p for p in plus if _c8_galois(p[0], 7) == p[0] and _c8_galois(p[1], 7) == p[1]}
    check("I = +K at (8, 7, 6): one Galois orbit of size 4 with t a primitive eighth root (field Q(zeta8)), and no real point",
          len(plus) == 4 and [len(o) for o in plus_orbits] == [4] and set().union(*plus_orbits) == plus
          and not real_plus and all(p[1][1] % 2 == 1 for p in plus),
          [len(o) for o in plus_orbits])
    discriminants = [Fraction(v[0]) ** 8 * Fraction(v[2]) ** 6 / Fraction(v[1]) ** 14 for v, _ in points[:2]]
    check("the discriminant a^8 c^6 / b^14 at both loci is K^2 = 782757789696/678223072849",
          all(d == K_CRITICAL ** 2 for d in discriminants) and K_CRITICAL ** 2 == Fraction(782757789696, 678223072849),
          discriminants)

    w3, w4 = _zeta16_c8(-translation[2]), _zeta16_c8(-translation[3])
    image = ({(_c8_mul(u, w3), _c8_mul(t, w4)) for (u, t) in minus}
             if w3 is not None and w4 is not None else None)
    check("the translation (zeta, zeta, zeta^-2, zeta^2) carries the critical points of (8, -7, 6) onto those of (8, 7, 6), "
          "with (u, t) -> (z3^-1 u, z4^-1 t)", image is not None and image == plus,
          None if image is None else len(image))
    moved = (_c8_mul(_c8(1, 0), w3), _c8_mul(_c8(1, 0), w4)) if w3 is not None and w4 is not None else None
    check("the translation carries the point (1, 1) of (8, -7, 6) to (x, x^7) = (zeta^2, zeta^-2), a point of the I = +K orbit",
          moved == (_c8(1, 1), _c8(1, 7)) and moved in plus, moved)

    I_exp = tuple(4 * m1[i] + 3 * m4[i] - 7 * m2[i] for i in range(4))
    ratio_exp = tuple(u2[i] - m1[i] for i in range(4))
    e_translation = tuple(x % 16 for x in translation)
    check("a^4 c^3 / b^7 is multiplied by z^(0, 0, 0, 28) under c_m -> c_m z^m (exponent 4 m1 + 3 m4 - 7 m2 = (0, 0, 0, 28)), "
          "and the translation multiplies it by -1",
          I_exp == (0, 0, 0, 28) and pairing(I_exp, e_translation) == 8, (I_exp, pairing(I_exp, e_translation)))
    check("the b pair stays equal under the rescaling iff z^(0, 0, 0, 8) = 1 (m3 - m2 = (0, 0, 0, 8)), and the translation "
          "has character 1 on it", d32 == (0, 0, 0, 8) and pairing(d32, e_translation) == 0, d32)
    check("the coefficients of u2 and a keep their ratio iff z^(2, 0, 0, -1) = 1 (u2 - a = (2, 0, 0, -1)), and the translation "
          "has character 1 on it", ratio_exp == (2, 0, 0, -1) and pairing(ratio_exp, e_translation) == 0, ratio_exp)

    admissible = [e for e in itertools.product(range(16), repeat=4)
                  if pairing(I_exp, e) == 8 and pairing(d32, e) == 0 and pairing(ratio_exp, e) == 0]
    check("over all sixteenth-root exponent vectors, the admissible rescalings (I flipped, pair kept, u2/a kept) are the "
          "2048 vectors with e1 odd and e4 = 2 e1 mod 16, with e2 and e3 free",
          len(admissible) == 2048 and all(e[0] % 2 == 1 and e[3] == (2 * e[0]) % 16 for e in admissible), len(admissible))
    check(f"the translation (zeta, zeta, zeta^-2, zeta^2), with exponent vector {e_translation} mod 16, is admissible",
          e_translation in set(admissible), e_translation)
    odd_first = sorted({e[0] for e in admissible})
    phi = sum(1 for e in range(16) if math.gcd(e, 16) == 1)
    check("every admissible z1 is a primitive sixteenth root, so Q(z1) = Q(zeta16), of degree phi(16) = 8",
          odd_first == list(range(1, 16, 2)) and phi == 8, (odd_first, phi))
    check("no real rescaling flips I: z4^28 >= 0 for real z4, and the real sixteenth roots e4 in {0, 8} give 28 e4 = 0 mod 16, "
          "not 8", all((28 * e) % 16 != 8 for e in (0, 8)), [(28 * e) % 16 for e in (0, 8)])
    return results


def replay_dual_face(primal, first=82, second=99, expected=PULSAR_DUAL_FACE):
    """Replay pulsar's confirmation (board #4013; D44) that F(99, 82) is the M-side dual face of the N-edge conv(v99, v82),
    against the pinned primal list and the eight pinned active rays. The M-side polytope is conv(active rays), and its
    lattice points are the points m in the box of the active rays with <m, w> >= -1 at each of the eight N-side vertices w.
    The facets of the N-side polytope through both points are the dual vertices that take the value -1 at both, and their
    common lattice points are the points of the minimal face. The dual face is the set of M-side lattice points m with
    <m, v> = -1 at both points. Returns (name, passed, detail) triples."""
    results = []

    def check(name, passed, detail=""):
        results.append((name, bool(passed), detail))

    block = primal["ks_74_4_04_canonical_primal_lattice_and_T_action"]
    pts = _ints(block["primal_points_N"])
    dual = _ints(block["dual_vertices_M"])
    a, b = pts[first], pts[second]
    facets = [m for m in dual if _dot(m, a) == -1 and _dot(m, b) == -1]
    common = [w for w in pts if all(_dot(m, w) == -1 for m in facets)]
    check("the facets through the two points are four, and their common lattice points are the two points alone, "
          "so their minimal face is the edge",
          len(facets) == 4 and sorted(common) == sorted({a, b}), f"{len(facets)} facets")
    m_lattice = _lattice_points(_vertices(ACTIVE_TARGET), *_box(ACTIVE_TARGET))
    face = sorted(m for m in m_lattice if _dot(m, a) == -1 and _dot(m, b) == -1)
    check("the M-side dual face of the edge has exactly the five pinned lattice points: the four facet normals and "
          "the interior point (-2, -1, 0, 0)",
          set(face) == set(expected), f"{len(face)} points")
    check("the dual face is two-dimensional, as the dual of an edge must be",
          _affine_rank(face) == 3, f"affine rank {_affine_rank(face)}")
    return results


def replay_primal(primal, marks):
    """Replay pulsar's primal ray list for KS_74_4_04 (board #2742, artifact at commit 836d600f; D38) against the lane's
    own polytope of the pinned active rays, the pinned exchange and the pinned Case I marks. The fans behind the digests
    are not pinned, so the digests are checked only for agreement between the two pinned files."""
    results = []

    def check(name, passed, detail=""):
        results.append((name, bool(passed), detail))

    block = primal["ks_74_4_04_canonical_primal_lattice_and_T_action"]
    summary = primal["d23_seven_star_crosswalk"]
    records = summary["records"]
    pts = _ints(block["primal_points_N"])
    origin = (0, 0, 0, 0)
    dual = _ints(block["dual_vertices_M"])
    T = _ints(EXCHANGE)
    perm = [int(i) for i in block["primal_point_permutation_under_T"]]
    swaps = block["key_case1_swaps"]
    target_marks = [m for m in marks["case1_marks"] if m["parent_polytope_id"] == TARGET]
    mark_by_id = {m["id"]: m for m in marks["case1_marks"]}

    check("the artifact has the pinned schema and cites the pinned Case I marks bytes",
          primal.get("schema_version") == PRIMAL_SCHEMA and primal.get("case1_p2_marks_sha256") == MARKS_SHA256)
    check("the artifact is KS_74_4_04, and its vertex hash is that of the two pinned KS_74_4_04 marks",
          block["polytope_id"] == TARGET and len(target_marks) == 2
          and all(m["b2_vertex_hash_id"] == block["b2_vertex_hash_id"] for m in target_marks))
    check("the primal list has 100 distinct integer points, the origin first",
          len(pts) == 100 == int(block["total_primal_points"]) and len(set(pts)) == 100 and pts[0] == origin)
    check("points 1 to 99 are the nonzero points in lexicographic order, as the ordering rule says",
          pts[1:] == tuple(sorted(pts[1:])) and origin not in pts[1:])
    lattice = set(_lattice_points(ACTIVE_TARGET, *_box(_vertices(ACTIVE_TARGET))))
    check("the list is the set of lattice points of the polytope cut out by the pinned active rays, 100 in all",
          set(pts) == lattice and len(lattice) == ANTICANONICAL_POINTS, len(lattice))
    vertices = _vertices(ACTIVE_TARGET)
    facets = {v for v in ACTIVE_TARGET if _affine_rank([w for w in vertices if _dot(v, w) == -1]) == 4}
    check("the seven dual vertices are exactly the active rays that define facets of that polytope",
          set(dual) == facets and len(dual) == 7, f"{len(facets)} facet-defining rays")

    def on_facets(p):
        return [j for j, m in enumerate(dual) if _dot(m, p) == -1]

    check("the origin lies on no facet, and every other listed point lies on at least one",
          not on_facets(origin) and all(on_facets(p) for p in pts[1:]))
    rays = {i for i in range(1, 100) if len(on_facets(pts[i])) >= 2}
    interior = {i for i in range(1, 100) if len(on_facets(pts[i])) == 1}
    check("78 points lie on two or more facets (the rays) and 21 in the relative interior of one facet",
          len(rays) == 78 and len(interior) == 21, f"{len(rays)} rays, {len(interior)} interior")
    active = [int(i) for i in block["active_primal_ray_indices"]]
    check("active_primal_ray_indices is exactly the set of those 78 rays, with no repeats",
          sorted(active) == sorted(rays) and len(set(active)) == len(active) == 78)
    check("the stated involution is the lane's pinned exchange", _ints(block["dual_row_involution_T"]) == T)
    index = {p: i for i, p in enumerate(pts)}
    images = [index.get(_dual_action(T, p)) for p in pts]
    check("T maps the list onto itself", all(i is not None for i in images))
    fixed = sum(1 for i in range(len(perm)) if perm[i] == i)
    check("the stated permutation is the computed one, an involution with 18 fixed points",
          len(perm) == 100 and all(0 <= j < 100 for j in perm) and images == perm
          and all(perm[perm[i]] == i for i in range(100)) and fixed == 18, f"{fixed} fixed")
    check("<u T, T p> = <u, p> for the eight pinned active rays u and all 100 points",
          all(_dot(_vecmat(u, T), _dual_action(T, p)) == _dot(u, p) for u in ACTIVE_TARGET for p in pts))
    t = (1, 1, 1, 1)
    t_image = _dual_action(T, t)
    check("T preserves (1, 1, 1, 1) mod 2, as the parity claim says",
          all((a - b) % 2 == 0 for a, b in zip(t_image, t)) and block["parity_t_1111_in_N_mod2_preserved"] is True,
          str(t_image))
    check("point 11 is (-1, -1, 1, 1) and point 13 is (-1, -1, 1, 3), as the swap record says",
          int(swaps["R11_index"]) == 11 and int(swaps["R13_index"]) == 13
          and pts[11] == tuple(swaps["R11_coord"]) == (-1, -1, 1, 1)
          and pts[13] == tuple(swaps["R13_coord"]) == (-1, -1, 1, 3))
    check("T exchanges points 11 and 13, as the stated image indices say",
          perm[11] == 13 == int(swaps["R11_image_index"]) and perm[13] == 11 == int(swaps["R13_image_index"]))

    def star_agrees(name, other):
        ids = [int(i) for i in swaps[f"{name}_star_indices"]]
        coords = [tuple(c) for c in swaps[f"{name}_star_coords"]]
        image_ids = [int(i) for i in swaps[f"{name}_star_image_indices"]]
        return (all(pts[i] == c for i, c in zip(ids, coords))
                and [perm[i] for i in ids] == image_ids
                and image_ids == [int(i) for i in swaps[f"{other}_star_indices"]]
                and [_dual_action(T, c) for c in coords] == [pts[i] for i in image_ids])

    check("the R11 and R13 star lists sit at their listed coordinates, and T carries each star onto the other",
          star_agrees("R11", "R13") and star_agrees("R13", "R11"))
    target_records = [r for r in records if r["parent_polytope_id"] == TARGET]
    check("the five KS_74_4_04 records put their target rays and star vertices at the listed coordinates",
          len(target_records) == 5 and all(
              pts[int(r["target_ray"])] == tuple(r["target_ray_coord"])
              and all(pts[int(i)] == tuple(c) for i, c in zip(r["star_verts"], r["star_vert_coords"]))
              for r in target_records))
    check("every target ray and star vertex of those five records is one of the 78 rays",
          all({int(r["target_ray"]), *(int(i) for i in r["star_verts"])} <= rays for r in target_records))
    check("the crosswalk summary counts agree with the records: 7 records, 6 distinct (polytope, ray) pairs, 4 exact matches and 3 record-only marks",
          len(records) == int(summary["exploratory_star_records_count"]) == 7
          and len({(r["parent_polytope_id"], int(r["target_ray"])) for r in records})
          == int(summary["distinct_polytope_ray_pairs_count"]) == 6
          and sum(r["exact_match_in_case1_p2_marks"] is True for r in records)
          == int(summary["exact_full_fan_matches_with_case1_p2_marks"]) == 4
          and sum(r["exact_match_in_case1_p2_marks"] is False for r in records)
          == int(summary["additional_d23_only_marks_count"]) == 3)

    def joins(r):
        mark = mark_by_id.get(r["matched_case1_mark_id"])
        digest = r["canonical_compact_fan_sha256"]
        return (mark is not None and mark["primal_fan_sha256"] == digest and mark["id"].endswith("_" + digest[:8])
                and mark["parent_polytope_id"] == r["parent_polytope_id"] and mark["target_ray"] == r["target_ray"]
                and mark["star_verts"] == r["star_verts"] and mark["fan_cones"] == r["fan_cones"]
                and mark["fan_seed"] == r["fan_seed"])

    matched = [r for r in records if r["exact_match_in_case1_p2_marks"] is True]
    unmatched = [r for r in records if r["exact_match_in_case1_p2_marks"] is False]
    pinned_digests = {m["primal_fan_sha256"] for m in marks["case1_marks"]}
    check("the four matched records join the pinned marks on the full 64-hex digest, parent, ray, star, cone count and seed",
          len(matched) == 4 and all(joins(r) for r in matched))
    check("the three unmatched records carry digests that no pinned mark has",
          len(unmatched) == 3 and all(r["canonical_compact_fan_sha256"] not in pinned_digests for r in unmatched))
    check("the union of distinct canonical marks is 14: the 11 pinned marks and the 3 record-only digests",
          len(marks["case1_marks"]) == 11 and len(pinned_digests) == 11
          and len(pinned_digests | {r["canonical_compact_fan_sha256"] for r in unmatched})
          == int(summary["union_distinct_canonical_case1_marks_count"]) == 14)
    check("the two pinned KS_74_4_04 marks carry the artifact's dual vertices",
          all(_ints(m["dual_vertices_M"]) == dual for m in target_marks))
    return results


def replay(export_path=EXPORT, bridge_path=BRIDGE, handoff_path=HANDOFF, six_path=SIX_EXPORT,
           primal_path=PRIMAL, marks_path=MARKS):
    """Replay the export. Refuses an export whose bytes are not the pinned bytes."""
    digest = hashlib.sha256(Path(export_path).read_bytes()).hexdigest()
    if digest != EXPORT_SHA256:
        raise ValueError(f"{Path(export_path).name}: sha256 {digest} is not the pinned {EXPORT_SHA256}")
    export = sj.load(str(export_path))
    bridge = sj.load(str(bridge_path))
    handoff = sj.load(str(handoff_path))
    digests = []
    for key, path, label in (
        ("inputs/sl4z_bridge_ks74_4_04.json", bridge_path, "bridge"),
        ("inputs/b1b_to_b2_handoff.json", handoff_path, "handoff"),
    ):
        local = hashlib.sha256(Path(path).read_bytes()).hexdigest()
        pinned_by_export = export["source_input_sha256"][key]
        digests.append((f"B6b's {label} digest equals the lane's {label} file", local == pinned_by_export,
                        local[:8]))
    six_digest = hashlib.sha256(Path(six_path).read_bytes()).hexdigest()
    if six_digest != SIX_EXPORT_SHA256:
        raise ValueError(f"{Path(six_path).name}: sha256 {six_digest} is not the pinned {SIX_EXPORT_SHA256}")
    six = sj.load(str(six_path))
    primal_digest = hashlib.sha256(Path(primal_path).read_bytes()).hexdigest()
    if primal_digest != PRIMAL_SHA256:
        raise ValueError(f"{Path(primal_path).name}: sha256 {primal_digest} is not the pinned {PRIMAL_SHA256}")
    marks_digest = hashlib.sha256(Path(marks_path).read_bytes()).hexdigest()
    if marks_digest != MARKS_SHA256:
        raise ValueError(f"{Path(marks_path).name}: sha256 {marks_digest} is not the pinned {MARKS_SHA256}")
    primal = sj.load(str(primal_path))
    marks = sj.load(str(marks_path))
    return (digests + replay_objects(export, bridge, handoff) + replay_six_monomial(six, export)
            + replay_sign_branches(six) + replay_voxel_smith(six) + replay_orbit_substitution()
            + replay_critical_orbit(six) + replay_primal(primal, marks) + replay_dual_face(primal))


def main():
    results = replay()
    for name, passed, detail in results:
        suffix = f" | {detail}" if detail != "" else ""
        print(("PASS " if passed else "FAIL ") + name + suffix)
    passed = sum(1 for _, ok, _ in results if ok)
    verdict = "PASS" if passed == len(results) else "FAIL"
    print(f"crosswalk replay: {verdict} | checks {passed}/{len(results)}")
    return 0 if verdict == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
