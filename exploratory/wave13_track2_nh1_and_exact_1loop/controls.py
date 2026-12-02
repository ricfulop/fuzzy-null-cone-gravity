"""Ball-robust Farkas witnesses using the reference moment of the full cone grid."""

from fractions import Fraction
from math import ceil, floor

import clarabel
import numpy as np
from scipy.sparse import csc_matrix, coo_matrix, vstack

from common import HERE, save_result
from dispersion import finite_system, moments, wave12
from spectral import SPECTRA

SCALE = 10**12
BRIDGE_HIGH_LAM = (1.80e18/wave12.pc.M_PL_GEV)**2


def fixed_eft_problem(system, lam):
    """The same finite-transfer constraints, with the local couplings pinned to zero."""
    shape_sc, shape_cp = system["C_sc"].shape[1], system["C_0p"].shape[1]
    n = shape_sc + 3*shape_cp
    aeq = np.hstack(tuple(system[k] for k in ("C_sc","C_0p","C_4p","C_04")))
    caps_sc = np.asarray([v[3]/lam for v in system["sc_meta"]])
    caps_cp = np.asarray([v[3]/lam for v in system["cp_meta"]])
    bounds = np.r_[caps_sc,caps_cp,caps_cp,np.zeros(shape_cp)]
    column_scale = np.r_[caps_sc,caps_cp,caps_cp,caps_cp]
    unbounded = ~np.isfinite(column_scale)
    column_scale[unbounded] = 1/np.linalg.norm(aeq[:, unbounded], axis=0)
    scaled = aeq * column_scale
    ref = scaled[-2]
    ref_norm = np.linalg.norm(ref)
    v = ref/ref_norm
    other = np.delete(scaled,-2,axis=0)
    parallel = other @ v
    u,s,vt = np.linalg.svd(other - parallel[:, None]*v,full_matrices=False)
    rank = int(np.sum(s > s[0]*1e-8))
    scaled_eq = np.vstack((v,vt[:rank]))

    def transform(rhs):
        g = rhs[-2]/ref_norm
        return np.r_[g, u[:,:rank].T @ (np.delete(rhs,-2)-parallel*g)/s[:rank]]

    cone_rows, cone_cols, vals, cone_rhs = [], [], [], []
    cones = [clarabel.ZeroConeT(rank+1)]

    def add(width, entries, rhs):
        offset = len(cone_rhs)
        cone_rhs.extend(rhs)
        for row,col,v in entries:
            cone_rows.append(row+offset)
            cone_cols.append(col)
            vals.append(v)
        assert len(rhs) == width

    add(2*shape_sc, [(j,j,-1.) for j in range(shape_sc)]
        + [(shape_sc+j,j,1.) for j in range(shape_sc)], [0.]*shape_sc+[1.]*shape_sc)
    cones.append(clarabel.NonnegativeConeT(2*shape_sc))
    for j, cap in enumerate(caps_cp):
        a,b,c = shape_sc+j,shape_sc+shape_cp+j,shape_sc+2*shape_cp+j
        entries = [(0,a,-1.), (0,b,-1.), (1,a,-1.), (1,b,1.), (2,c,-2.)]
        add(3,entries,[0.,0.,0.])
        cones.append(clarabel.SecondOrderConeT(3))
        if np.isfinite(cap):
            add(3,[(i,k,-v) for i,k,v in entries],[2.,0.,0.])
            cones.append(clarabel.SecondOrderConeT(3))
    inequalities = coo_matrix((vals,(cone_rows,cone_cols)),shape=(len(cone_rhs),n))
    matrix = vstack([csc_matrix(scaled_eq),inequalities],format="csc")
    return matrix, aeq, np.array(cone_rhs), cones, bounds, transform, column_scale


def scaled_interval(x):
    """Enclose the exact binary64 input and a radius of 1/SCALE."""
    value = Fraction.from_float(float(x))*SCALE
    return floor(value)-1,ceil(value)+1


def audit_grid(r):
    system = finite_system(wave12._build_ir_smeared_system(R=r))
    matrix, aeq, cone_rhs, cones, caps, transform, column_scale = fixed_eft_problem(system,BRIDGE_HIGH_LAM)
    # The witness functional selects cf3 in the unprojected equality system.
    row = aeq[-2]
    support = np.flatnonzero(row)
    assert np.all(row[support]>0) and np.all(np.isfinite(caps[support]))
    triples = []
    for j in support:
        lo,hi = scaled_interval(row[j])
        _,upper_cap = scaled_interval(caps[j])
        assert lo > 0 and upper_cap > 0
        triples.append((lo,hi,upper_cap))
    upper = sum(hi*cap for _,hi,cap in triples)
    targets = (-1.,float(Fraction(upper,SCALE*SCALE)*Fraction(11,10)+1))
    signs = ("reversed_absorptive_moment","cap_overshoot")
    results = {}
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.max_threads = 2
    settings.tol_feas = 1e-9
    settings.tol_gap_abs = 1e-9
    settings.tol_gap_rel = 1e-9
    positive = .05*column_scale
    positive[aeq.shape[1]-system["C_04"].shape[1]:] = 0.
    # Positive forward and full equality witness in the identical cone grid.
    good = clarabel.DefaultSolver(csc_matrix((len(caps),len(caps))),np.zeros(len(caps)),
                                  matrix,np.r_[transform(aeq @ positive),cone_rhs],cones,settings).solve()
    assert str(good.status) in ("Solved","AlmostSolved"), good.status
    source = system["v_pole"]+sum(moments(system,BRIDGE_HIGH_LAM,SPECTRA["SM"],.01).values())
    for name, target in zip(signs,targets):
        rhs = source.copy()
        rhs[-2] = target
        cp = clarabel.DefaultSolver(csc_matrix((len(caps),len(caps))),np.zeros(len(caps)),
                                    matrix,np.r_[transform(rhs),cone_rhs],cones,settings).solve()
        assert str(cp.status) == "PrimalInfeasible", (r,name,cp.status)
        lo,hi = scaled_interval(target)
        results[name] = {"status":str(cp.status), "target":target, "target_interval_S":[lo,hi]}
    assert results[signs[0]]["target_interval_S"][1] < 0
    assert results[signs[1]]["target_interval_S"][0]*SCALE > upper
    return {
        "R":r, "positive_status":str(good.status), "support_count":len(triples),
        "exact_structural_zeros":len(row)-len(support), "row_cap_upper_numerator_S_sq":upper,
        "column_intervals_S":triples, "cases":results,
    }


def emit_lean(audits):
    lines = [
        "import Init", "", "set_option maxHeartbeats 0",
        "set_option maxRecDepth 100000", "",
        "namespace Track2ControlData", "",
        "def valid (xs : List (Int × Int × Int)) : Bool :=",
        "  xs.all fun (l,h,c) => decide (0 < l ∧ l ≤ h ∧ 0 < c)", "",
        "def upper (xs : List (Int × Int × Int)) : Int :=",
        "  xs.foldl (fun acc (_,h,c) => acc + h*c) 0", "",
    ]
    for a in audits:
        tag = f"r{a['R']}"
        lines.append(f"def {tag} : List (Int × Int × Int) := [")
        lines.extend(f"  ({lo}, {hi}, {cap}){',' if i+1<len(a['column_intervals_S']) else ''}"
                     for i,(lo,hi,cap) in enumerate(a["column_intervals_S"]))
        neg = a["cases"]["reversed_absorptive_moment"]["target_interval_S"][1]
        pos = a["cases"]["cap_overshoot"]["target_interval_S"][0]
        lines.extend([
            "]", "",
            f"theorem {tag}_coefficient_ball : valid {tag} = true := by decide",
            f"theorem {tag}_negative_ball : ({neg} : Int) < 0 := by decide",
            f"theorem {tag}_overshoot_ball : upper {tag} < ({pos} : Int) * {SCALE} := by decide",
            f"#print axioms {tag}_coefficient_ball",
            f"#print axioms {tag}_negative_ball",
            f"#print axioms {tag}_overshoot_ball", "",
        ])
    lines.append("end Track2ControlData")
    (HERE/"control_data.lean").write_text("\n".join(lines)+"\n")


def main():
    audits = [audit_grid(r) for r in (8,10)]
    save_result("control_results.json",{"scale":SCALE,"circuits":audits})
    emit_lean(audits)


if __name__ == "__main__":
    main()
