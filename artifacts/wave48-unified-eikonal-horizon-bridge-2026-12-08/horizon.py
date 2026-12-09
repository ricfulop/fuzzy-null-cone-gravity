"""Finite-cutoff principal-series diagnostics at the actual area-dependent q."""
import math
from pathlib import Path
import sys

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import svds

from verdict import DESIGN

W45 = Path(__file__).resolve().parent.parent / "wave45_principal3d_unitary_uq_so31"
sys.path.insert(0, str(W45))
import common as C  # noqa: E402
import s2_hopf  # noqa: E402

PARTICLES = ("g", "f", "fbar")
PRODUCTS = (("g", "g"), ("g", "f"), ("f", "f"))


def _norm_cols(matrix):
    return float(np.linalg.norm(matrix.toarray() if sparse.issparse(matrix) else matrix, 2))


def _sparse_norm(matrix):
    if not matrix.nnz:
        return 0.
    return float(svds(matrix, k=1, which="LM", return_singular_vectors=False,
                      v0=np.random.default_rng(48).standard_normal(min(matrix.shape)), tol=1e-9)[0])


def single_ops(cl, p):
    """Diagonalize Kz separately in each magnetic block and assemble CSR operators."""
    dim = cl["dim"]
    lp = sparse.csr_matrix(cl["Lp"])
    kp = sparse.csr_matrix(cl["Kp"])
    lz, kz = (sparse.csr_matrix(cl[key][2]) for key in ("L", "K"))
    ap, am = (lp+1j*kp)*0.5, (lp.getH()+1j*kp.getH())*0.5
    bp, bm = (lp-1j*kp)*0.5, (lp.getH()-1j*kp.getH())*0.5
    a_rows, a_cols, a_data = [], [], []
    b_data = []
    spin = (cl["k0"]+1j*cl["rho"]-1)/2
    for m2 in np.unique(cl["m2"]):
        where = np.flatnonzero(cl["m2"] == m2)
        eigenvalues, vectors = np.linalg.eigh(kz[where, :][:, where].toarray())
        values = (m2/2+1j*eigenvalues)/2
        coeff = np.sqrt(C.gfun(spin-values, p, "A")*C.gfun(spin+values+1, p, "A"))
        a_rows.extend(np.repeat(where, len(where)))
        a_cols.extend(np.tile(where, len(where)))
        a_data.extend(((vectors*coeff) @ vectors.conj().T).ravel())
        b_data.extend(((vectors*coeff.conj()) @ vectors.conj().T).ravel())
    fa = sparse.csr_matrix((a_data, (a_rows, a_cols)), shape=(dim, dim))
    fb = sparse.csr_matrix((b_data, (a_rows, a_cols)), shape=(dim, dim))
    su = {"EA": ap @ fa, "FA": fa @ am, "Az": (lz+1j*kz)*0.5,
          "EB": bp @ fb, "FB": fb @ bm, "Bz": (lz-1j*kz)*0.5}
    lops, kops = C.cartesian(su)
    return lops+kops


def single_row(area, compare_dense=False):
    nsh, p = C.shells(area), C.p_of(area)
    out, errors = {}, []
    for name in PARTICLES:
        cl = C.gn_classical(*C.PARTICLES[name], nsh)
        idx = np.flatnonzero(C.ir_mask(cl, C.IR_SINGLE))
        ops = single_ops(cl, p)
        row = {"dimension":cl["dim"], "ir_columns":len(idx), "pairs":{}}
        her = [(op-op.getH()).tocsr() for op in ops]
        row["hermiticity_ir"] = max(_norm_cols(m[:, idx]) for m in her)
        row["hermiticity_full_max_entry"] = max(float(np.max(np.abs(m.data), initial=0)) for m in her)
        for (s, t), tag in zip(C.PAIRS, C.PAIR_NAMES):
            defect = ops[s] @ ops[t] - ops[t] @ ops[s]
            for c, k in C.target_terms(s, t):
                defect -= c*ops[k]
            row["pairs"][tag] = {"ir": _norm_cols(defect[:, idx]), "full": _sparse_norm(defect)}
        if compare_dense:
            dense = C.particle(name, nsh, p, "A")
            d = C.defects_dense(dense["L"], dense["K"])
            errors += [abs(row["pairs"][tag]["ir"]-C.opnorm(d[tag][:, idx])) for tag in C.PAIR_NAMES]
            errors += [abs(row["pairs"][tag]["full"]-C.opnorm(d[tag])) for tag in C.PAIR_NAMES]
            errors += [float(np.max(np.abs(op.toarray()-full))) for op, full in zip(ops, dense["L"]+dense["K"])]
        out[name] = row
    return out, errors


def _sparse_factors(operators):
    return [[(coeff, sparse.csr_matrix(left), sparse.csr_matrix(right))
             for coeff, left, right in operator.terms] for operator in operators]


def _products(x, y, i1, i2):
    return sum((c*d)*sparse.kron((a @ p)[:, i1], (b @ q)[:, i2], format="csr")
               for c, a, b in x for d, p, q in y)


def _columns(x, i1, i2):
    return sum(c*sparse.kron(a[:, i1], b[:, i2], format="csr") for c, a, b in x)


def two_row(area, compare_dense=False):
    nsh, p = C.n_two(area), C.p_of(area)
    parts = {name:C.particle(name, nsh, p, "A") for name in ("f", "g")}
    out, errors = {}, []
    for n1, n2 in PRODUCTS:
        p1, p2 = parts[n1], parts[n2]
        i1, i2 = (np.flatnonzero(C.ir_mask(pt["cl"], C.IR_TWO)) for pt in (p1,p2))
        lops, kops = C.two_generators(p1, p2)
        gens = lops+kops
        ops = _sparse_factors(gens)
        pairs = {}
        for (s,t), tag in zip(C.PAIRS, C.PAIR_NAMES):
            defect = _products(ops[s], ops[t], i1, i2)-_products(ops[t], ops[s], i1, i2)
            for c, k in C.target_terms(s, t):
                defect -= c*_columns(ops[k], i1, i2)
            pairs[tag] = _norm_cols(defect)
            if compare_dense:
                target = C.commutator_defect_cols(gens, s, t, i1, i2)
                errors.append(float(np.linalg.norm(defect.toarray()-target, 2)))
        out[n1+n2] = {
            "components": [p1["cl"]["dim"], p2["cl"]["dim"]],
            "ir_columns": len(i1)*len(i2),
            "pairs": pairs,
            "hermiticity_ir": max(_norm_cols(_columns(_sparse_factors(
                [C.herm_defect_two(p1, p2, g, i)])[0], i1, i2)) for i,g in enumerate(gens)),
        }
    return out, errors


def entropy(area, cell_area):
    # W46 coarse-graining: use the physical area for the finite g⊗g factor.
    n = C.n_cell_of_area(math.floor(area/cell_area))
    dim = (C.shells(area)+3)**2-4
    k = n//2
    catalan = math.comb(2*k, k)//(k+1)
    value = 2*math.log(catalan)+(48*n-1)*math.log(2)+2*math.log(dim)
    return dict(area=area, n_cell=n, entropy=value, dim_g=dim, catalan_digits=len(str(catalan)))


def run(progress):
    design = DESIGN["u2"]
    minimum = 32*math.pi**2/design["species_mass_over_mp"]**2
    compression, dense = [], []
    areas = [*design["small_area_controls"], 65536, *design["high_areas"]]
    for idx, area in enumerate(areas, 1):
        compare = area in design["small_area_controls"]
        single, err1 = single_row(area, compare_dense=compare)
        two, err2 = two_row(area, compare_dense=compare)
        if compare:
            dense.append(dict(area=area, observables=len(err1)+len(err2), error=max(err1+err2)))
        closure = s2_hopf.closure_rung("A", area)
        exchange = s2_hopf.r_unitarity_diagnostic("A", area)
        coassoc = s2_hopf.coassoc_rung("A", area)
        s = max(pair["ir"] for part in single.values() for pair in part["pairs"].values())
        t = max(value for part in two.values() for value in part["pairs"].values())
        scale = 4*math.pi/area
        compression.append(dict(area=area, p=C.p_of(area), q=C.qval(C.p_of(area), "A").real,
                                single_shell_cutoff=C.shells(area), two_shell_cutoff=C.n_two(area),
                                single_pairs=min(len(p["pairs"]) for p in single.values()),
                                two_pairs=min(len(p["pairs"]) for p in two.values()),
                                single_ir_columns=min(p["ir_columns"] for p in single.values()),
                                two_ir_columns=min(p["ir_columns"] for p in two.values()),
                                single_ir=s, two_ir=t, ir_hermiticity=max(
                                    max(p["hermiticity_ir"] for p in single.values()),
                                    max(p["hermiticity_ir"] for p in two.values())),
                                planck_scale=scale, single_subdominance_ratio=s/scale, two_subdominance_ratio=t/scale,
                                hopf_closure=max(p["closure"] for p in closure["products"].values()),
                                exchange_unitarity=exchange["r_dagger_r_minus_1"],
                                single=single, two=two, closure=closure, exchange=exchange, coassociativity=coassoc))
        progress("principal_series", idx, of=len(areas), unit="areas",
                 m={"single_ratio": s/scale, "two_ratio": t/scale})
    cell = minimum/(4*math.pi)
    counts = [entropy(2**power, cell) for power in range(design["counting_dyadic_min_power"]-1,
                                                        design["counting_dyadic_max_power"]+1)]
    for previous, row in zip(counts[:-1], counts[1:]):
        exponent = math.log2(row["entropy"]/previous["entropy"])
        row.update(alpha_dyadic=exponent, alpha_dyadic_gap=abs(exponent-1))
    return dict(minimum_area=minimum, cell_area=cell, compression=compression,
                dense_comparison=dense, counting=counts)
