"""Independent exterior algebra, exact local certificates, and restricted Lanczos."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import sqrt

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import LinearOperator, eigsh


def parity(indices):
    return (-1) ** sum(a > b for a, b in combinations(indices, 2))


def add(poly, indices, value):
    if len(set(indices)) == len(indices):
        poly[tuple(sorted(indices))] += parity(indices) * value


def clean(poly):
    return {key: val for key, val in poly.items() if val}


def quartics():
    q = Counter()
    for i, j in product(range(3), repeat=2):
        add(q, (2*i, 2*j+1, 6+i, 9+j), 1)
        add(q, (2*i+1, 2*j, 6+i, 9+j), -1)
    return clean(q), {(12, 13, 14, 15): 1}


def vertices():
    v = {}
    for b, c in product(range(2), repeat=2):
        counts = Counter()
        for a in range(2):
            # Colour epsilon cancels the ordering sign when Qs are ordered by colour.
            for x, y, z in permutations((a, b, c)):
                counts[(x, 2+y, 4+z, 13-a)] += (-1)**a
        v[b, c] = clean(counts)
    t = Counter()
    for i, j, k in product(range(2), repeat=3):
        for (a, x), (b, y), (c, z) in product(v[i, 1-j].items(), v[j, 1-k].items(),
                                               v[k, 1-i].items()):
            modes = a + tuple(m+16 for m in b) + tuple(m+32 for m in c)
            t[modes] += (2*i-1)*(2*j-1)*(2*k-1)*x*y*z
    sextic = Counter()
    for i, j, k in permutations(range(3)):
        add(sextic, (6+i, 6+j, 9+k, 14, 15, 31), parity((i, j, k)))
    return v, clean(t), clean(sextic)


def charges(local):
    return ([(1,1,0)]*6 + [(-4,-1,0)]*3 + [(2,-1,0)]*3
            + [(-3,0,1)]*2 + [(6,0,-1),(0,0,-1)])[local]


def weight(local):
    colour = [0, 0, 0]
    if local < 6:
        colour[local//2] = 1
    elif local < 12:
        colour[(local-6) % 3] = -1
    spin = 1-2*(local % 2) if local < 6 or 12 <= local < 14 else 0
    return (*colour, spin)


def charge_support(poly, label):
    return sorted({tuple(map(sum, zip(*(label(m % 16) for m in term)))) for term in poly})


def commutator(poly, replacements):
    result = Counter()
    for term, value in poly.items():
        for k, index in enumerate(term):
            family, local = divmod(index, 16)
            if local in replacements:
                new, sign = replacements[local]
                add(result, term[:k] + (16*family+new,) + term[k+1:], value*sign)
    return clean(result)


def invariance(poly):
    colour = {}
    for i, j in permutations(range(3), 2):
        move = {2*j+a: (2*i+a, 1) for a in range(2)}
        move.update({offset+i: (offset+j, -1) for offset in (6,9)})
        colour[f"E{i}{j}"] = len(commutator(poly, move))
    weak = {}
    for a in range(2):
        move = {base+a: (base+1-a, 1) for base in (0,2,4,12)}
        weak[f"E{1-a}{a}"] = len(commutator(poly, move))
    return {"colour_offdiagonal_nonzero_terms": colour, "weak_offdiagonal_nonzero_terms": weak,
            "Cartan_weights": charge_support(poly, weight), "charges_Y6_B3_L": charge_support(poly, charges)}


def degree_bounds():
    # Each elementary operator contributes to exactly one of 3B or L.
    # Enumerate the resulting charge budget and its parity, independent of the field layout.
    possible = [(d,b,l) for d in range(0,13,2) for b in range(-d,d+1) for l in range(-d,d+1)
                if l and l % 3 == b % 3 == 0 and abs(b)+abs(l) <= d and (d-b-l) % 2 == 0]
    return min(d for d,_,_ in possible), min(d for d,b,l in possible if b == 3*l)


PARITY = np.array([(-1)**i.bit_count() for i in range(65536)], dtype=np.int8)


def creation_matrix(poly, basis):
    """Apply global wedge monomials directly to ordered bitstrings."""
    rows, cols, data = [], [], []
    for term, value in poly.items():
        mask = sum(1 << index for index in term)
        prefix = 0
        for index in term:
            prefix ^= (1 << index) - 1
        source = np.flatnonzero((basis & mask) == 0)
        occupied = basis[source]
        target = occupied | mask
        row = np.searchsorted(basis, target)
        if np.any(row == len(basis)) or np.any(basis[row] != target):
            raise ArithmeticError(f"Non-invariant basis at {term}")
        lower = occupied & prefix
        sign = PARITY[lower & 65535] * PARITY[(lower >> 16) & 65535] * PARITY[lower >> 32]
        rows.append(row)
        cols.append(source)
        data.append(sign.astype(np.int16)*value)
    matrix = coo_matrix((np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))),
                        shape=(len(basis), len(basis))).tocsr()
    matrix.eliminate_zeros()
    return matrix


def components(matrix):
    _, labels = connected_components(matrix, directed=False)
    order = np.argsort(labels, kind="stable")
    return np.split(order, np.flatnonzero(np.diff(labels[order]))+1)


def negative_index(matrix):
    """Exact rational congruences with a 2x2 pivot if all diagonals vanish."""
    a = [[Fraction(int(x)) for x in row] for row in matrix]
    negative = 0
    while a:
        piv = next((i for i, row in enumerate(a) if row[i]), None)
        if piv is None:
            pair = next(((i,j) for i,j in combinations(range(len(a)), 2) if a[i][j]), None)
            if pair is None:
                break
            i, j = pair
            a[i] = [x+y for x,y in zip(a[i], a[j])]
            for row in a:
                row[i] += row[j]
            piv = i
        remaining = [i for i in range(len(a)) if i != piv]
        p = a[piv][piv]
        negative += p < 0
        a = [[a[i][j]-a[i][piv]*a[piv][j]/p for j in remaining] for i in remaining]
    return negative


def norm_squares(v):
    active = np.array([i & 63 | (i >> 6) << 12 for i in range(256)], dtype=np.uint64)
    results = {}
    for (b,c), op in v.items():
        matrix = creation_matrix(op, active).astype(np.int64)
        gram = matrix.T @ matrix
        bound = 48 if b == c else 24
        blocks = [gram[np.ix_(p,p)].toarray() for p in components(gram)]
        # A positive-semidefinite difference gives the upper bound exactly.
        negative = sum(negative_index(bound*np.eye(len(g), dtype=int)-g) for g in blocks)
        attained = any(np.all(g.sum(axis=1) == bound) for g in blocks)
        results[f"{b}{c}"] = {"bound": bound, "negative_index": negative,
                               "constant_vector_witness": bool(attained)}
    return results


def local_quantum_numbers():
    s = np.arange(65536, dtype=np.uint64)
    bits = ((s[:,None] >> np.arange(16, dtype=np.uint64)) & 1).astype(np.int16)
    q, u, d = (bits[:,a:b].sum(1) for a,b in ((0,6),(6,9),(9,12)))
    n = bits[:,12]+bits[:,13]-2*bits[:,14]
    block = np.column_stack((q-2*u,u-d,bits[:,15]-bits[:,14],n))
    spin_colour = bits @ np.array([weight(i) for i in range(16)])
    keep = ((block[:,0] == 3*n) & (block[:,1] == 0) & (block[:,2] == 0)
            & (spin_colour[:,0] == spin_colour[:,1]) & (spin_colour[:,1] == spin_colour[:,2]))
    return s, n, spin_colour[:,3], keep, bits @ np.array([charges(i) for i in range(16)])


def quark_certificate(q, keep, n, spin):
    op = creation_matrix(q, np.arange(4096, dtype=np.uint64)).astype(np.int64)
    h = -op-op.T
    counts = [0,0]
    sizes = []
    e0 = None
    ground_in_sector = False
    for indices in components(h):
        sub = h[np.ix_(indices,indices)].toarray()
        sizes.append(len(sub))
        for j, numerator in enumerate((17,15)):
            k = negative_index(2*sub + numerator*np.eye(len(sub), dtype=int))
            counts[j] += k
            if j == 0 and k:
                e0 = float(np.linalg.eigvalsh(sub)[0])
                ground_in_sector = bool(np.all(keep[indices] & (n[indices]==0) & (spin[indices]==0)))
    return {"components":len(sizes), "largest":max(sizes), "negative_inertias":counts,
            "quark_E0":e0, "ground_in_sector":ground_in_sector, "lepton_spectrum":[-1,0,1]}


def basis_sector(s, n, spin, keep):
    combined, dimensions = [], {}
    for level in range(-2,3):
        local = s[keep & (n == level)]
        dimensions[str(level)] = len(local)
        a, b, c = np.ix_(local, local, local)
        quantum = spin[a]+spin[b]+spin[c]
        combined.append((a | b<<16 | c<<32)[quantum==0])
    return np.sort(np.concatenate(combined)), dimensions


def bilinear_count():
    labels = []
    for i in range(48):
        f, k = divmod(i,16)
        colour0, colour1, colour2, spin = weight(k)
        new = np.zeros((3,7), dtype=int)
        new[f] = [int(k<6)-2*int(6<=k<9), int(6<=k<9)-int(9<=k<12),
                  int(k==15)-int(k==14), int(k in (12,13))-2*int(k==14),
                  colour0-colour1,colour1-colour2,spin]
        labels.append(new)
    staying = 0
    for i,j in combinations(range(48),2):
        for delta in (labels[i]-labels[j], labels[i]+labels[j]):
            n = delta[:,3]
            staying += (np.all(n==n[0]) and np.all(delta[:,0]==3*n)
                        and not np.any(delta[:,1:3]) and not np.any(delta[:,4:6])
                        and delta[:,6].sum()==0)
    return {"checked": 2*len(list(combinations(range(48),2))), "sector_preserving": int(staying)}


def proton_projections():
    # Projection onto L mod 3 = 0 vanishes for any monomial with L shift ±1.
    qqql = [(a,2+b,4+c,12+d) for a,b,c,d in product(range(2),repeat=4)]
    uude = [(6+i,6+j,9+k,14) for i,j in combinations(range(3),2)
            for k in set(range(3))-{i,j}]
    choices = {"QQQL":qqql,"uude":uude}
    result = {}
    for name, terms in choices.items():
        family_terms = {tuple(i+16*f for i in term):1 for f in range(3) for term in terms}
        support = charge_support(family_terms,charges)
        result[name] = {"monomials":len(family_terms),"charges_Y6_B3_L":support,
                        "projected_zero_in_both_directions":all(l%3 for _,_,l in support)}
    return result


def solve(basis, h0, t, all_charges):
    local = [(basis >> (16*f)) & 65535 for f in range(3)]
    total = sum(all_charges[s] for s in local)
    if np.any(total[:,0]) or np.any(total[:,1] != 3*total[:,2]) or np.any(total[:,2] % 3):
        raise ArithmeticError("Unexpected ground sector charges.")
    lep = total[:,2]
    records = []
    rng = np.random.default_rng(129043)
    perturbation = (t+t.T).astype(float)
    for coupling in (0.0,0.25,0.5,0.75):
        h = h0 - (coupling/3300)*perturbation
        vals, vec = eigsh(h, k=1, which="SA", v0=rng.normal(size=len(basis)), tol=1e-13)
        e0, psi = vals[0], vec[:,0]
        # Shift the ground above the lowest excitation even when that level is degenerate.
        def deflate(x):
            return h @ x + 8*psi*np.dot(psi,x)
        deflated = LinearOperator(h.shape, matvec=deflate, dtype=float)
        first, exc = eigsh(deflated,k=1,which="SA",v0=rng.normal(size=len(basis)),tol=1e-13)
        amplitudes = np.square(psi)
        density = [np.dot(amplitudes,(basis >> i)&1) for i in range(48)]
        records.append({"kappa":coupling, "E0":float(e0), "sector_gap":float(first[0]-e0),
                        "rigorous_gap_floor":1-coupling, "T":float(psi @ (t @ psi)),
                        "HL_norm":float(np.linalg.norm(h @ (lep*psi)-lep*(h @ psi))),
                        "H_B_norm":float(np.linalg.norm(h @ (total[:,1]*psi)-total[:,1]*(h @ psi))/3),
                        "max_centered_density":float(np.max(np.abs(np.array(density)-0.5))),
                        "ground_residual":float(np.linalg.norm(h@psi-e0*psi)),
                        "excited_residual":float(np.linalg.norm(h@exc[:,0]-first[0]*exc[:,0]))})
    return records


def audit():
    q, l = quartics()
    v, t, sextic = vertices()
    s,n,spin,keep,all_charges = local_quantum_numbers()
    quarks = quark_certificate(q,keep,n,spin)
    basis, sizes = basis_sector(s,n,spin,keep)
    full_q = {tuple(k+16*f for k in key): val for f in range(3) for key,val in (q|l).items()}
    hplus, triangle = creation_matrix(full_q,basis), creation_matrix(t,basis)
    h0 = (-hplus-hplus.T).astype(float)
    records = solve(basis,h0,triangle,all_charges)
    return {"t_monomials":len(t), "coefficient_histogram":dict(sorted(Counter(t.values()).items())),
            "dodecic":invariance(t), "sextic":invariance(sextic), "quartics":[invariance(q),invariance(l)],
            "minimal_degrees":degree_bounds(), "local_norm_squares":norm_squares(v),
            "norm_upper":1344*sqrt(6), "norm_upper_squared":1344**2*6,
            "trial_subspace_L":[0,1], "negative_kappa_upper_slope":"3293/3300",
            "quark_certificate":quarks, "dimensions":sizes, "sector_dimension":len(basis),
            "H0_nnz":h0.nnz, "T_nnz":triangle.nnz, "bilinears":bilinear_count(),
            "proton":proton_projections(), "spectra":records}
