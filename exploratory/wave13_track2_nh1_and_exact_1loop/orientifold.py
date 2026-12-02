"""Exact bulk D6 census on the factorizable, no-discrete-torsion Z2 x Z2 lattice."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import gcd, prod, sqrt

import numpy as np

from common import save_result

TILTS = ((0, 0, 0), (0, 0, 1), (0, 1, 1), (1, 1, 1))
RANKS = (4, 2, 2)


def image(cycle):
    return tuple((n, -ell) for n, ell in cycle)


def charge(cycle):
    (n1, l1), (n2, l2), (n3, l3) = cycle
    return n1*n2*n3, -n1*l2*l3, -l1*n2*l3, -l1*l2*n3


def odd_charge(cycle):
    (n1, l1), (n2, l2), (n3, l3) = cycle
    return l1*l2*l3, l1*n2*n3, n1*l2*n3, n1*n2*l3


def intersections(left, right, tilt):
    vals = []
    for (n, ell), (p, q), flag in zip(left, right, tilt, strict=True):
        det, remainder = divmod(n*q - ell*p, 2**flag)
        if remainder:
            raise ValueError("Cycle outside the integral tilted lattice")
        vals.append(det)
    return tuple(vals)


def higgs_sectors(b, c, tilt):
    out = []
    for partner in (c, image(c)):
        local = intersections(b, partner, tilt)
        nz = [abs(i) for i in local if i]
        out.append((local, abs(prod(local)), prod(nz) if len(nz) == 2 else 0))
    return out


def fillers(tilt):
    x, y, z = (2**flag for flag in tilt)
    return (
        ((x, 0), (y, 0), (z, 0)),
        ((x, 0), (0, y), (0, -z)),
        ((0, x), (y, 0), (0, -z)),
        ((0, x), (0, -y), (z, 0)),
    )


def rref(rows, ncols):
    rows = [[Fraction(v) for v in row] for row in rows]
    pivots = []
    for col in range(ncols):
        row = len(pivots)
        pivot = next((i for i in range(row, len(rows)) if rows[i][col]), None)
        if pivot is None:
            continue
        rows[row], rows[pivot] = rows[pivot], rows[row]
        scale = rows[row][col]
        rows[row] = [v / scale for v in rows[row]]
        for i, rec in enumerate(rows):
            if i != row and rec[col]:
                rows[i] = [u - rec[col]*v for u, v in zip(rec, rows[row])]
        pivots.append(col)
    return rows, pivots


def det3(a, b, c):
    return a[0]*(b[1]*c[2]-b[2]*c[1]) - a[1]*(b[0]*c[2]-b[2]*c[0]) + a[2]*(b[0]*c[1]-b[1]*c[0])


def calibrate(cycles):
    """Find a strictly positive rational null vector of (-k0,k1,k2,k3)."""
    matrix = [(-k0, k1, k2, k3) for k0, k1, k2, k3 in map(odd_charge, cycles)]
    matrix = list(dict.fromkeys(row for row in matrix if any(row)))
    # The rank-three case has a one-dimensional kernel.
    for triple in combinations(matrix, 3):
        cols = list(zip(*triple))
        vector = [(-1)**i * det3(*(col for j, col in enumerate(cols) if j != i)) for i in range(4)]
        if any(vector):
            if not (min(vector) > 0 or max(vector) < 0):
                return None
            if any(sum(u*v for u, v in zip(row, vector)) for row in matrix):
                return None
            return tuple(Fraction(v, vector[0]) for v in vector)
    # The simplex slice of a rational cone has a positive point iff its
    # nonnegative vertices cover all coordinates. Their sum is a witness.
    total = [Fraction(0)] * 4
    for size in range(1, 4):
        for support in combinations(range(4), size):
            equations = [[row[i] for i in support] + [0] for row in matrix]
            equations.append([1] * (size + 1))
            reduced, pivots = rref(equations, size)
            if len(pivots) != size or any(row[-1] for row in reduced[size:]):
                continue
            vertex = [row[-1] for row in reduced[:size]]
            if min(vertex) >= 0:
                for index, value in zip(support, vertex):
                    total[index] += value
    if min(total) <= 0:
        return None
    return tuple(v / total[0] for v in total)


def real_period(cycle, weights):
    return sum(Fraction(q)/w for q, w in zip(charge(cycle), weights, strict=True))


def canonical_pool(tilt, wrapping, cap):
    """Primitive (n,m) box with a cap on the four actual even charges."""
    all_axes = []
    for flag, canonical_sign in zip(tilt, (True, True, False)):
        axis = []
        for n, m in product(range(-wrapping, wrapping+1), repeat=2):
            if gcd(n, m) != 1:
                continue
            ell = (2**flag)*m + flag*n
            if not canonical_sign or (n, ell) > (0, 0):
                axis.append((n, ell))
        all_axes.append(axis)
    pool = []
    for cycle in product(*all_axes):
        q = charge(cycle)
        if max(map(abs, q)) > cap or max(q) <= 0 or sum(v < 0 for v in q) > 1:
            continue
        k0, k1, k2, k3 = odd_charge(cycle)
        coeffs = (-k0, k1, k2, k3)
        if any(coeffs) and (min(coeffs) >= 0 or max(coeffs) <= 0):
            continue
        pool.append(cycle)
    return pool


def witness(visible, tilt, hidden=(), invariant_right=False):
    step = 2**sum(tilt)
    ranks = (4, 2, 1) if invariant_right else RANKS
    remainder = [8 - sum(rank*q for rank, q in zip(ranks, col))
                 for col in zip(*map(charge, visible))]
    for rank, cycle in hidden:
        remainder = [r - rank*q for r, q in zip(remainder, charge(cycle))]
    if any(r < 0 or r % step for r in remainder):
        return None
    f = fillers(tilt)
    stacks = tuple(zip(ranks, visible)) + tuple(hidden) + tuple(
        (r//step, cycle) for r, cycle in zip(remainder, f) if r
    )
    probes = tuple(sum(rank*prod(intersections(cycle, probe, tilt)) for rank, cycle in stacks)
                   for probe in f)
    if any(k % 2 for k in probes):
        return None
    weights = calibrate([cycle for _, cycle in stacks])
    if weights is None:
        return None
    periods = [real_period(cycle, weights) for _, cycle in stacks]
    if min(periods) <= 0:
        return None
    left, b, c = visible
    bc = higgs_sectors(b, c, tilt)
    if invariant_right:
        bc = bc[:1]
    chiral, vec = (sum(row[i] for row in bc) for i in (1, 2))
    a_b = tuple(prod(intersections(left, z, tilt)) for z in (b, image(b)))
    a_c = tuple(prod(intersections(left, z, tilt)) for z in (c, image(c)))
    hidden_chiral = [[prod(intersections(v, h, tilt)) for _, h in stacks[3:]] for v in visible]
    self_indices = []
    for cycle in visible:
        i_aa = prod(intersections(cycle, image(cycle), tilt))
        i_o6 = (8//step)*sum(prod(intersections(cycle, p, tilt)) for p in f)
        # Bulk O6 homology has a different multiplicity from a probe USp stack.
        sym = Fraction(i_aa, 2) - Fraction(i_o6, 4)
        anti = Fraction(i_aa, 2) + Fraction(i_o6, 4)
        self_indices.append([str(sym), str(anti)])
    rr = [sum(m*q for m, q in zip((m for m, _ in stacks), col))
          for col in zip(*(charge(cycle) for _, cycle in stacks))]
    chi = [sqrt(float(weights[i] / (weights[j]*weights[k])))
           for i, j, k in ((1, 2, 3), (2, 1, 3), (3, 1, 2))]
    return {
        "tilt": tilt,
        "visible_ab": a_b, "visible_ac": a_c, "bc_sectors": bc,
        "rank_and_cycles": stacks, "rr_total": rr, "probe_intersections": probes,
        "visible_hidden_intersections": hidden_chiral,
        "symmetric_antisymmetric_indices": self_indices,
        "calibration_weights": list(map(str, weights)), "chi_effective": chi,
        "real_periods": list(map(str, periods)),
        "chiral_bidoublets": chiral, "vectorlike_bidoublet_pairs_at_coincidence": vec,
        "wave11_count_at_coincidence": chiral + vec,
        "doublet_pairs_at_coincidence": chiral + 2*vec,
        "doublet_pairs_after_lifting_parallel_sectors_only": chiral,
        "single_parallel_separation": [
            {"lifted_sector":i, "torus_1_indexed":local.index(0)+1,
             "remaining_doublet_pairs":chiral+2*(vec-lifted)}
            for i,(local,_,lifted) in enumerate(bc) if lifted
        ],
    }


def scan(tilt, wrapping, cap):
    if not any(tilt):
        return {"tilt": tilt, "proof": "Even image-summed chiral intersection excludes three families."}
    pool = canonical_pool(tilt, wrapping, cap)
    q = np.array([charge(c) for c in pool], dtype=np.int64)
    odd = np.array([odd_charge(c) for c in pool], dtype=np.int64)
    step = 2**sum(tilt)
    target = 3*step//2
    hist = Counter()
    usp_hist = Counter()
    probes = fillers(tilt)
    probe_charges = np.array([charge(c) for c in probes],dtype=np.int64)
    separated_hist = Counter()
    counts = Counter()
    examples = {}
    separated_diagnostics = Counter()
    groups = defaultdict(list)
    for i, row in enumerate(q):
        groups[tuple(int(v) for v in row)].append(i)
    # One hidden U(d) of rank 1..4, with a negative even charge that is
    # needed for an over-saturated visible channel. Low multiplicities only.
    negative = {}
    for channel in range(4):
        ids = np.flatnonzero(q[:, channel] < 0)
        ranks = np.tile(np.arange(1, 5), len(ids))
        ids = np.repeat(ids, 4)
        negative[channel] = (ids, ranks, q[ids]*ranks[:, None])
    for a, ka in enumerate(odd):
        contractions = q @ (ka * np.array([1, -1, -1, -1]))
        b_list = np.flatnonzero(contractions == -target)
        c_list = np.flatnonzero(contractions == target)
        if not b_list.size:
            continue
        for pi,probe in enumerate(probes):
            if prod(intersections(pool[a],probe,tilt)) != -3:
                continue
            ps_rem = 8 - 4*q[a] - 2*q[b_list] - probe_charges[pi]
            for bi in np.flatnonzero(np.all((ps_rem >= 0) & (ps_rem % step == 0),axis=1)):
                hit = witness((pool[a],pool[b_list[bi]],probe),tilt,invariant_right=True)
                if hit:
                    usp_hist[hit["wave11_count_at_coincidence"]] += 1
        if not c_list.size:
            continue
        rem = 8 - 4*q[a] - 2*q[b_list, None, :] - 2*q[c_list, :]
        ids = np.argwhere(np.all((rem >= 0) & (rem % step == 0), axis=2))
        counts["rr_compatible_visible_triples"] += len(ids)
        for bi, ci in ids:
            visible = pool[a], pool[b_list[bi]], pool[c_list[ci]]
            hit = witness(visible, tilt)
            if hit is None:
                continue
            n = hit["wave11_count_at_coincidence"]
            chir = hit["chiral_bidoublets"]
            hist[n] += 1
            separated_hist[chir] += 1
            if chir in (1,2):
                left = [i for i,v in enumerate(hit["visible_ab"]) if v]
                right = [i for i,v in enumerate(hit["visible_ac"]) if v]
                needed = {i ^ j for i in left for j in right}
                cubic_support = sum(hit["bc_sectors"][i][1] for i in needed)
                self_exotics = any(Fraction(pair[0]) for pair in hit["symmetric_antisymmetric_indices"])
                self_exotics |= bool(Fraction(hit["symmetric_antisymmetric_indices"][0][1]))
                hidden_chiral = any(i for row in hit["visible_hidden_intersections"] for i in row)
                if cubic_support == 0:
                    separated_diagnostics[f"chiral_{chir}_all_disk_cubics_forbidden"] += 1
                if not self_exotics and not hidden_chiral:
                    separated_diagnostics[f"chiral_{chir}_no_detected_chiral_exotics"] += 1
            if "min" not in examples or n < examples["min"]["wave11_count_at_coincidence"]:
                examples["min"] = hit
            if chir == 1 and "one_chiral" not in examples:
                examples["one_chiral"] = hit
        # Vectorized Higgs filter before scanning hidden charges.
        b_cycles = np.asarray([pool[i] for i in b_list], dtype=np.int64)
        c_cycles = np.asarray([pool[i] for i in c_list], dtype=np.int64)
        x = b_cycles[:, None, :, 0]*c_cycles[None, :, :, 1]
        y = b_cycles[:, None, :, 1]*c_cycles[None, :, :, 0]
        scores = np.zeros(rem.shape[:2], dtype=np.int64)
        for d in (x-y, -x-y):
            abs_d = np.abs(d // np.array([2**k for k in tilt]))
            scores += np.prod(np.maximum(abs_d, 1), axis=2)*(np.count_nonzero(abs_d, axis=2) >= 2)
        for bi, ci in np.argwhere((scores <= 2) & (np.count_nonzero(rem < 0, axis=2) == 1)):
            counts["low_higgs_visibles_with_one_negative_rr"] += 1
            visible = pool[a], pool[b_list[bi]], pool[c_list[ci]]
            rem_row = rem[bi, ci]
            hidden_ids, ranks, hidden_q = negative[int(np.argmin(rem_row))]
            remaining = rem_row - hidden_q
            viable = np.flatnonzero(np.all((remaining >= 0) & (remaining % step == 0), axis=1))
            counts["low_higgs_one_hidden_rr_balanced"] += len(viable)
            for i in viable:
                hit = witness(visible, tilt, ((int(ranks[i]), pool[hidden_ids[i]]),))
                if hit:
                    counts["low_higgs_one_hidden_calibrated"] += 1
                    examples.setdefault("low_higgs_one_hidden", hit)
    return {
        "tilt": tilt, "pool_size": len(pool), "distinct_even_charges": len(groups),
        "coincident_wave11_counts": dict(sorted(hist.items())),
        "chiral_only_counts": dict(sorted(separated_hist.items())),
        "invariant_right_coincident_counts": dict(sorted(usp_hist.items())),
        "low_chiral_diagnostics": dict(separated_diagnostics),
        "filter_counts": dict(counts), "examples": examples,
    }


PUBLISHED = {
    # 2112.09630 Tables 3 and 4, ranks in the Wave 11 gauge-rank convention.
    "He_Li_Sun_model_1": (((1, 1), (1, 0), (1, -1)),
                       ((-1, 0), (-1, 3), (1, 1)),
                       ((0, 1), (-1, 3), (-1, 1))),
    "He_Li_Sun_model_2": (((1, -1), (-1, 1), (1, -1)),
                       ((0, 1), (-2, 1), (-1, 1)),
                       ((-1, 0), (5, 2), (-1, 1))),
}


def main():
    published = {name: witness(cycles, TILTS[1]) for name, cycles in PUBLISHED.items()}
    for row in published.values():
        assert sum(row["visible_ab"]) == 3 and sum(row["visible_ac"]) == -3
    # A rank-two calibration omitted by the floating line-point selector.
    usp_control = (((1,-3),(1,0),(1,3)), ((1,-4),(2,1),(1,-3)), fillers(TILTS[1])[1])
    exact_usp = witness(usp_control, TILTS[1], invariant_right=True)
    assert exact_usp and exact_usp["wave11_count_at_coincidence"] == 8
    output = {"published_controls": published, "invariant_R_line_witness": exact_usp, "searches": []}
    for wrapping, cap in ((4, 24), (6, 48)):
        sectors = []
        for tilt in TILTS:
            row = scan(tilt, wrapping, cap)
            sectors.append(row)
            print(wrapping, cap, tilt, row.get("coincident_wave11_counts"), row.get("filter_counts"), flush=True)
        output["searches"].append({"abs_n_m": wrapping, "max_abs_even_charge": cap, "sectors": sectors})
    save_result("orientifold_results.json", output)


if __name__ == "__main__":
    main()
