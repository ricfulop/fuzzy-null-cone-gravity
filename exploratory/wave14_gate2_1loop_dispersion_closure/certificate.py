"""Export a capped B3 separator using exact rationals and the Gate 0 verifier."""

from fractions import Fraction as F
from hashlib import sha256
from math import ceil, floor
import json

import numpy as np
from scipy.linalg import qr
from scipy.optimize import linprog
from scipy.sparse import eye, hstack

from diagnose import HERE, LAM, eliminate
from dispersion import moments
from grid import Grid, setup, heavy, contact, local
from spectral import SPECTRA

S = 10**12
INPUT_RADIUS = F(1, 10**9)
KEYS = ("g0", "g2", "g3", "g4")
HEADER = "gate0_soundness.lean"


def exact(value):
    return F.from_float(float(value))


def dot(values, multiplier):
    return sum((exact(v)*y for v,y in zip(values,multiplier)), F(0))


def annihilate(contacts, approximate):
    """Keep free weights and recover pivot weights in exact Fraction arithmetic."""
    matrix = np.asarray(contacts).T
    _, _, order = qr(matrix, pivoting=True)
    piv = order[:matrix.shape[0]]
    remaining = order[matrix.shape[0]:]
    weights = [F(round(v*10**12), 10**12) for v in approximate]
    aug = [[exact(row[j]) for j in piv]+[-sum(exact(row[j])*weights[j] for j in remaining)]
           for row in matrix]
    for i in range(len(piv)):
        pivot = max(range(i,len(piv)),key=lambda j: abs(aug[j][i]))
        aug[i], aug[pivot] = aug[pivot], aug[i]
        aug[i] = [x/aug[i][i] for x in aug[i]]
        for j in range(len(piv)):
            if j != i:
                aug[j] = [x-aug[j][i]*y for x,y in zip(aug[j],aug[i])]
    for col,row in zip(piv,aug):
        weights[col] = row[-1]
    size = sum(map(abs, weights))
    return [y/size for y in weights] if size else None


def data(grid, keys=KEYS, lam=LAM, theory="SM", resolution=.01, order=64):
    sys = setup(grid)
    n = grid.r+1
    rows = np.r_[np.arange(2*n,3*n), 4*n,4*n+1]
    nn, psd, cn, cp, _ = heavy(grid, sys)
    uncapped = ~np.isfinite(cp)
    # B3 and both reference rows see only the diagonal. B2-only tail and
    # mixed-column zeros are structural and are absent from this contraction.
    assert not np.any(psd[:,2,rows])
    assert not np.any(psd[uncapped][:,:,rows])
    nn = np.vstack((nn[:,rows], psd[~uncapped][:,0,rows],psd[~uncapped][:,1,rows]))
    caps = np.r_[cn,cp[~uncapped],cp[~uncapped]]/lam
    contacts = np.column_stack([contact(sys,k)[rows] for k in keys])
    sources = {name:v[rows] for name,v in moments(sys,lam,SPECTRA[theory],resolution,order).items()}
    return nn, caps, contacts, sources


def fit(data, include=None):
    nn, caps, contacts, sources = data
    use = sources.keys() if include is None else include
    rhs = sum(sources[k] for k in use)
    nn_a, _, b, transform = eliminate(nn, np.empty((0,3,len(rhs))), rhs,
                                      contacts.T.tolist(), np.arange(len(rhs)))
    # A cap-aware separating functional minimizes y.b + sum_i c_i max(0,-a_i.y).
    # The Lorentz constraints are unnecessary here since each principal diagonal
    # independently lies in [0,cap]. This is a relaxation of the joint SDP.
    scaled = nn_a*caps[:,None]
    scale = 1/max(np.max(abs(b)), 1e-12)
    lp = linprog(np.r_[b*scale,np.ones(len(nn))],
                 A_ub=hstack([-scaled*scale,-eye(len(nn))],format="csc"),
                 b_ub=np.zeros(len(nn)),
                 bounds=[(-1,1)]*len(b)+[(0,None)]*len(nn), method="highs")
    if not lp.success:
        raise RuntimeError(lp.message)
    return annihilate(contacts, transform.T@lp.x[:len(b)])


def enclose(values):
    scaled = [v*S for v in values]
    rounded = [round(v) for v in scaled]
    radius = ceil(INPUT_RADIUS*S + max(abs(v-n) for v,n in zip(scaled,rounded)))
    return rounded,radius


def audit(data, y, include=None):
    nn, caps, contacts, sources = data
    for c in contacts.T:
        assert dot(c,y) == 0
    coefficients,eA = enclose([dot(row,y) for row in nn])
    running_cap = [ceil(exact(c)*S) for c in caps]
    pieces = {name:dot(row,y) for name,row in sources.items()}
    keys = pieces.keys() if include is None else include
    [b],eB = enclose([sum(pieces[k] for k in keys)])
    lower = sum(max(0,eA-a)*c for a,c in zip(coefficients,running_cap))
    return dict(a=coefficients,c=running_cap,eA=eA,eB=eB,b=b,lower=lower,
                margin=float(F(-S*(b+eB)-lower,S*S)),
                shifts={k:float(v) for k,v in pieces.items()},
                y=list(map(str,y)))


def exchange(grid, y):
    """The negative of a3^2 times its local exchange column is on the cone side."""
    sys = setup(grid)
    n = grid.r+1
    q = sys["p"]**2
    a3sq = local(sys,0*q,q*q,q,0*q,grid.q0,0.)
    pairing = dot(-a3sq[np.r_[np.arange(2*n,3*n),4*n,4*n+1]],y)
    [center],radius = enclose([pairing])
    assert center > radius
    return {"center":center,"radius":radius,"exact":str(pairing)}


def ablations(y):
    """Measure projected deficits with the same L1-normalized 4x separator."""
    out = {}
    d = data(Grid(4))
    for label, inc in {
        "matched": tuple(d[-1]),
        "soft_only": ("soft",),
        "hard_only": ("gr_remainder","matter","one_minus_rational"),
        "pole_or_relabelled_g0": (),
    }.items():
        out[label] = audit(d,y,inc)["margin"]
    for label,args in {
        "E_0p03": {"resolution":.03},
        "E_0p1": {"resolution":.1},
        "low_gap": {"lam":LAM*(7.68e17/1.8e18)**2},
        "pure_GR": {"theory":"GR"},
        "MSSM": {"theory":"MSSM"},
        "MSSM_SUGRA": {"theory":"MSSM_SUGRA"},
        "mass_support_1p2": {},
    }.items():
        d = data(Grid(4,heavy_min=1.2) if label=="mass_support_1p2" else Grid(4),**args)
        out[label] = audit(d,y)["margin"]
    for label,grid in (("p_min_0p02",Grid(4,p_min=.02)),("q0_0p0004",Grid(4,q0=.0004))):
        d = data(grid)
        alternative = fit(d)
        out[label] = audit(d,alternative)["margin"] if alternative else None
    return out


def emit(certs):
    # Unmodified soundness body from the pinned Gate 0 artifact. Gate 2 appends
    # a capped scalar reduction (only principal diagonals enter this subset).
    lines = [(HERE/HEADER).read_text(), (HERE/"capped_reduction.lean.inc").read_text()+"\n"]
    for name,c in certs.items():
        eA = c["eA"]
        # Rows whose full ball has nonnegative pairing enter only as a
        # nonnegative contribution. The public theorem uses a <= premise to
        # absorb their sum. The JSON and exact binding tests keep every row.
        kept = [(a,cap) for a,cap in zip(c["a"],c["c"]) if a < eA]
        a,caps = zip(*kept)
        definitions = []
        chunks = []
        for i in range(0,len(a),48):
            pairs = ", ".join(f"({v},{cap})" for v,cap in zip(a[i:i+48],caps[i:i+48]))
            chunk = f"{name}_chunk_{i//48}"
            lines.append(f"def {chunk} : List (Int × Int) := [{pairs}]")
            definitions.append(chunk)
            cost = sum(max(0,eA-v)*cap for v,cap in zip(a[i:i+48],caps[i:i+48]))
            theorem = chunk+"_deficit"
            lines.append(f"theorem {theorem} : deficit {eA} {chunk} = {cost} := by decide")
            chunks.append(theorem)
        agg = " ++ ".join(definitions)
        lines.extend([
            f"def {name}_rows := {agg}",
            f"def {name}_eA : Int := {eA}",
            f"def {name}_eB : Int := {c['eB']}",
            f"def {name}_rhs : Int := {c['b']}",
            f"def {name}_upperDeficit : Int := {c['lower']}",
            f"theorem {name}_budget : deficit {name}_eA {name}_rows = {name}_upperDeficit := by",
            f"  simp only [{name}_rows, deficit_append, {', '.join(chunks)}, {name}_eA]",
            "  decide",
            f"theorem {name}_sign : decide (scale * ({name}_rhs + {name}_eB) + {name}_upperDeficit < 0) = true := by decide",
            f"theorem {name}_ball_infeasible (D Q db : Int) (xs ds : List Int)",
            "    (hD : 1 ≤ D) (hQ : 1 ≤ Q)",
            f"    (hdb : -Q * {name}_eB ≤ db ∧ db ≤ Q * {name}_eB)",
            f"    (hx : valid D Q {name}_eA {name}_rows xs ds)",
            f"    (hLe : value Q {name}_rows xs ds ≤ D * (Q * {name}_rhs + db)) : False := by",
            f"  exact capped_ball D Q db xs ds {name}_rows {name}_eA {name}_eB {name}_rhs {name}_upperDeficit",
            f"    hD hQ hdb hx hLe {name}_budget {name}_sign",
            f"#print axioms {name}_ball_infeasible",
            f"def {name}_exchange : Int := {c['a3sq_exchange']['center']}",
            f"def {name}_exchangeRadius : Int := {c['a3sq_exchange']['radius']}",
            f"theorem {name}_with_exchange_infeasible (D Q db x dx : Int) (xs ds : List Int)",
            "    (hD : 1 ≤ D) (hQ : 1 ≤ Q) (hx0 : 0 ≤ x)",
            f"    (hdb : -Q * {name}_eB ≤ db ∧ db ≤ Q * {name}_eB)",
            f"    (hxd : -(Q * {name}_exchangeRadius) ≤ dx)",
            f"    (hx : valid D Q {name}_eA {name}_rows xs ds)",
            f"    (hEq : value Q {name}_rows xs ds + x * (Q * {name}_exchange + dx) =",
            f"      D * (Q * {name}_rhs + db)) : False := by",
            f"  have hc : {name}_exchangeRadius ≤ {name}_exchange := by decide",
            "  have hQ0 : 0 ≤ Q := by omega",
            "  have hc' := Int.mul_le_mul_of_nonneg_left hc hQ0",
            f"  have hd : 0 ≤ Q * {name}_exchange + dx := by omega",
            "  have hp := Int.mul_nonneg hx0 hd",
            f"  exact {name}_ball_infeasible D Q db xs ds hD hQ hdb hx (by omega)",
            f"#print axioms {name}_with_exchange_infeasible",
        ])
    lines.append("end Gate2")
    return "\n".join(lines)+"\n"


def main():
    grid4 = data(Grid(4))
    y = fit(grid4)
    assert y is not None
    certs = {"refine"+str(f):dict(audit(data(Grid(f)),y),a3sq_exchange=exchange(Grid(f),y))
             for f in (1,4,8)}
    assert all(c["margin"]>0 for c in certs.values())
    out = {"scale":S, "absolute_raw_input_ball":str(INPUT_RADIUS), "lambda":LAM, "bounds":certs, "ablations": ablations(y),
           "header_sha256":sha256((HERE/HEADER).read_bytes()).hexdigest()}
    (HERE/"certificate_results.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    (HERE/"wave14_gate2_no_go.lean").write_text(emit(certs))
    for k,c in certs.items():
        print(k,"margin",c["margin"],"B3/reference shifts",c["shifts"],flush=True)
    print(out["ablations"],flush=True)


if __name__ == "__main__":
    main()
