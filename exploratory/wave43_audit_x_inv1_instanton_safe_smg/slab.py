"""Exact rational Gauss reduction and paired floating-point eigensolver audit."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import comb, lcm

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh, expm_multiply

LOOP = Fraction(7,5)
K = Fraction(9,50)
TIME = 0.73


def flavours(occupied):
    counts = [sum(i%4 == f for i in occupied) for f in range(4)]
    a,b,c,d = counts
    return a-b,c-d,a+c


def flux(width, occupied):
    charges = [sum(i//8==s for i in occupied)%2 for s in range(width)]
    walls = [1^(len(occupied)%2)] + [0]*(width-2) + [1]
    return tuple(np.bitwise_xor.accumulate(np.array(charges)^walls)[:-1].tolist())


def gauss_ok(width, occupied, link):
    # Open boundary fluxes are zero and loops enter the divergence twice.
    return all((left^right) == (sum(i//8==s for i in occupied)%2
                                ^ (int(s==0)*(1^(len(occupied)%2)))
                                ^ int(s==width-1))
               for s,(left,right) in enumerate(zip((0,)+link,link+(0,))))


def lifted_hops(width, occupied):
    """Exterior-power lift of the one-body Wilson graph, plus wall-pair exchange."""
    for position, old in enumerate(occupied):
        s, within = divmod(old,8)
        chirality, flav = divmod(within,4)
        neighbour = 8*s + 4*(1-chirality) + flav
        possibilities = [(neighbour,Fraction(-1,4),0,None), (neighbour,1,1<<s,None)]
        across = s+1 if chirality else s-1
        if 0 <= across < width:
            possibilities.append((8*across+4*(1-chirality)+flav,1,0,min(s,across)))
        for new, amplitude, flip, transverse in possibilities:
            if new in occupied:
                continue
            updated = occupied[:position]+(new,)+occupied[position+1:]
            crossings = sum(min(old,new)<i<max(old,new) for i in occupied)
            yield tuple(sorted(updated)), amplitude*(-1)**crossings, flip, transverse

    a,b,c,d = range(8*width-4,8*width)
    matter = set(occupied)
    for initial, final in (((c,d),(a,b)),((a,b),(c,d))):
        if set(initial) <= matter and matter.isdisjoint(final):
            # Local pair operators are adjacent, so reordering past spectators cancels.
            yield tuple(sorted(matter.difference(initial).union(final))), -2, 0, None


def construct(width, count=2, sector=None):
    matter = [p for p in combinations(range(8*width),count) if sector is None or flavours(p)==sector]
    index = {p:i for i,p in enumerate(matter)}
    spin_space = 1<<width
    loops = np.arange(spin_space)
    transverse = [Fraction(7,20)*Fraction(2,5)**s for s in range(width-1)]
    scale = lcm(LOOP.denominator,K.denominator,4,*(x.denominator for x in transverse))
    loop_energy = np.array([int(scale*LOOP)*int(f).bit_count() for f in loops])
    loop_fp = [sum(1.4 for s in range(width) if f>>s&1) for f in loops]
    transverse_fp = [0.35*0.4**s for s in range(width-1)]
    links = {p:flux(width,p) for p in matter}
    rows, cols, values = [], [], []
    prior_diagonal = []
    groups = defaultdict(list)
    flips_checked = 0
    for i,p in enumerate(matter):
        here = i*spin_space+loops
        groups[flavours(p)].extend(here.tolist())
        link = links[p]
        if not gauss_ok(width,p,link):
            raise ArithmeticError("Invalid Gauss-law basis state")
        pairs = sum({8*width+k,8*width+k+1} <= set(p) for k in (-4,-2))
        offset = sum(int(scale*x)*bit for x,bit in zip(transverse,link))-scale*4*pairs
        rows.append(here)
        cols.append(here)
        values.append(loop_energy+offset)
        prior_diagonal.extend((np.asarray(loop_fp) + np.dot(transverse_fp,link) - 4*pairs).tolist())
        moves = [*lifted_hops(width,p),
                 *((p,-K,3<<s,None) for s in range(width-1))]
        for target, coefficient, flip, vertical in moves:
            moved = tuple(bit ^ int(j==vertical) for j,bit in enumerate(link))
            if not gauss_ok(width,target,moved) or moved != links[target]:
                raise ArithmeticError("Hamiltonian transition violates Gauss law")
            cols.append(here)
            rows.append(index[target]*spin_space+(loops^flip))
            values.append(np.full(spin_space,int(scale*coefficient),dtype=np.int64))
            flips_checked += 1
    matrix = coo_matrix((np.concatenate(values),(np.concatenate(rows),np.concatenate(cols))),
                        shape=(len(matter)*spin_space,)*2).tocsr()
    matrix.eliminate_zeros()
    if (matrix-matrix.T).nnz:
        raise ArithmeticError("Rational Hamiltonian is asymmetric")
    exact_float = matrix.astype(float)/scale
    reference_order = exact_float.copy()
    reference_order.setdiag(prior_diagonal)
    return exact_float, reference_order, matter, groups, scale, flips_checked


def max_entry(m):
    return float(np.max(np.abs(m)))


def diagnostic(sparse, values, vectors):
    """Gram-defect identity, evaluated on seven spread columns of each block."""
    n = len(values)
    d = np.exp(-1j*TIME*values)
    u = (vectors*d) @ vectors.T
    gram = vectors.T @ vectors
    gram.flat[::n+1] -= 1
    r = u.conj().T @ u
    r.flat[::n+1] -= 1
    pick = np.unique(np.linspace(0,n-1,7,dtype=int))
    cols = vectors[pick,:].T
    expected = vectors @ cols - np.eye(n)[:,pick]
    term = vectors @ (d.conj()[:,None]*(gram @ (d[:,None]*cols)))
    identity = max_entry(r[:,pick]-(expected+term))
    numerator = np.linalg.norm(sparse @ vectors-vectors*values)
    backward = float(numerator/np.linalg.norm(sparse.data))
    return {"unitarity_entry":max_entry(r), "orthogonality_entry":max_entry(gram),
            "orthogonality_frobenius":float(np.linalg.norm(gram)),
            "gram_identity_entry":identity, "relative_eigenpair_backward_fro":backward}


def worst_expm(block):
    pick = np.unique(np.linspace(0,block.shape[0]-1,7,dtype=int))
    initial = np.zeros((block.shape[0],len(pick)),dtype=complex)
    initial[pick,np.arange(len(pick))] = 1
    advanced = expm_multiply((-1j*TIME)*block,initial)
    returned = expm_multiply((1j*TIME)*block,advanced)
    hermitian_remnant = advanced.conj().T @ advanced-np.eye(len(pick))
    return {"columns":pick.tolist(), "roundtrip_entry":max_entry(returned-initial),
            "gram_entry":max_entry(hermitian_remnant)}


def charged(width, neutral_e0):
    rng = np.random.default_rng(101)
    energies = []
    for count in (1,3):
        charge = count-2
        matrix,*_ = construct(width,count,(charge,0,1+charge))
        e = eigsh(matrix,k=1,which="SA",return_eigenvectors=False,tol=1e-13,
                  v0=rng.normal(size=matrix.shape[0]))
        energies.append(float(e[0]-neutral_e0))
    return sum(energies)/2


def gauge_gap(width):
    bidiagonal = np.eye(width)*float(LOOP/2)+np.eye(width,k=1)*float(K)
    return float(2*np.linalg.svd(bidiagonal,compute_uv=False)[-1])


def round_plaquette_once(matrix):
    corrected = matrix.copy()
    plaquette = np.abs(corrected.data+float(K)) <= np.spacing(float(K))
    corrected.data[plaquette] = -float(K)
    return corrected


def audit_width(width, *, round_once=False):
    exact, reference, matter, groups, scale, checks = construct(width)
    if round_once:
        reference = round_plaquette_once(reference)
    if exact.shape[0] != (1<<width)*comb(8*width,2) or (reference-reference.T).nnz:
        raise ArithmeticError("Basis size or rounded-input symmetry failed")
    blocks = []
    extrema, emax = [],-np.inf
    for label, indices in sorted(groups.items()):
        block = reference[np.ix_(indices,indices)].tocsr()
        blocks.append((label,indices,block))
    if sum(block.nnz for _,_,block in blocks) != reference.nnz:
        raise ArithmeticError("Flavour quantum numbers do not define a block decomposition")
    solvers = {"scipy_default":eigh,"numpy":np.linalg.eigh}
    worst, max_stats = {}, {}
    for name, solver in solvers.items():
        records = []
        for label,indices,block in blocks:
            values,vectors = solver(block.toarray())
            records.append((diagnostic(block,values,vectors),label,block))
            if name == "numpy":
                extrema.extend([(float(values[j]),indices,vectors[:,j].copy()) for j in (0,1)])
                emax = max(emax, float(values[-1]))
        stats,label,block = max(records,key=lambda x:x[0]["unitarity_entry"])
        worst[name] = {"flavour_block":label,"block_dimension":block.shape[0],
                       "metrics":stats,"expm":worst_expm(block)}
        max_stats[name] = {metric:max(row[0][metric] for row in records) for metric in stats}
    extrema.sort(key=lambda level:level[0])
    e0,indices,ground = extrema[0]
    left = np.repeat([sum(i<4 for i in pair) for pair in matter],1<<width)
    exact_nz = exact.tocoo()
    loop_pop = np.array([i.bit_count() for i in range(1<<width)])
    electric_commutator = max_entry(exact_nz.data*(loop_pop[exact_nz.row % (1<<width)]
                                                    -loop_pop[exact_nz.col % (1<<width)]))
    return {"width":width,"dimension":exact.shape[0],"scale":scale,
            "gauss_transition_checks":checks,"exact_skew_nnz":(exact-exact.T).nnz,
            "loop_number_commutator_entry":electric_commutator,
            "matrix_input_rounding_entry":max_entry(np.hstack(([0.0],(exact-reference).data))),
            "neutral_gap":extrema[1][0]-e0,"ground_energy":e0,"emax":emax,
            "ground_full_residual":float(np.linalg.norm(
                (exact[:,indices] @ ground)-e0*np.bincount(indices,weights=ground,minlength=exact.shape[0]))),
            "charged_threshold":charged(width,e0),
            "left_occupation":float(np.dot(ground**2,left[indices])),
            "min_transfer_eigenvalue":float(np.exp(-0.2*emax)),
            "pure_gauge_gap":gauge_gap(width),"full_block_maxima":max_stats,
            "largest_unitarity_error_blocks":worst}


def audit():
    rows = [audit_width(width) for width in range(2,6)]
    return {"widths":rows,"analytic_pure_gauge_floor":str(LOOP-2*K),
            "gap_ratio_w5_w4":rows[-1]["neutral_gap"]/rows[-2]["neutral_gap"]}
