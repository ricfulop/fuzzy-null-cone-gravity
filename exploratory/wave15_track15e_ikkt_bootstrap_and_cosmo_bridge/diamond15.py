"""Casimir mask on a labelled direct sum, R=8 replay and thermal response controls."""

import argparse
from fractions import Fraction
from pathlib import Path

import clarabel
import numpy as np
from scipy import sparse
from scipy.linalg import eigh, expm
from scipy.special import eval_legendre, roots_legendre

from common import GATE3, GATE56, HERE, dump, load_sources, repo


def cut(s,j,b):
    return 4*j*(j+1)<=s*b*b


def impacts(module, meta):
    if meta[0] in ("h0+","h0-","h4+","h4-","2x2"):
        return 2*np.sqrt(meta[2]*(meta[2]+1)/float(meta[1]))
    # Large-spin tails use their impact-parameter limit labels.
    return module.meta_b(meta)


def build_context(root,module):
    module.gc.ATTACK1_DIR = root/"exploratory/nonstring_4d_graviton/attack1_extremal_spectrum"
    return module.load_r8_context()


def masks(module,ctx,b):
    return tuple(np.array([impacts(module,x)<=b for x in ctx[k]])
                 for k in ("sc_metas","psd_metas"))


def solve_dual(eqs, mask, sign):
    """Strict Farkas search for the affine, Schur-relaxed R=8 primal."""
    n = len(eqs["v_pole_s"])
    def row(vec, t=0., margin=0.):
        return np.r_[vec,t,margin]
    z = np.zeros(n)
    A = [np.array([row(eqs["v_f0_s"])])]
    rhs = [np.zeros(1)]
    cones = [clarabel.ZeroConeT(1)]
    # Separate with y.(sign pole) + t < 0, where a3² term is bounded below by -t.
    A.append(np.array([row(sign*eqs["v_pole_s"],1,1),
                       row(eqs["v_g0_s"],0,1),
                       *[row(-c,0,1) for c in eqs["M_sc_s"][mask[0]]]]))
    rhs.append(np.r_[-1.,np.zeros(len(A[-1])-1)])
    cones.append(clarabel.NonnegativeConeT(len(A[-1])))
    A.append(np.array([row(eqs["v_a3sq_s"],-1,2),row(eqs["v_a3sq_s"],1),
                       row(eqs["v_a3_s"])]))
    rhs.append(np.zeros(3))
    cones.append(clarabel.SecondOrderConeT(3))
    for u,v,w in zip(*(eqs[k][mask[1]] for k in ("M_0p_s","M_4p_s","M_04_s"))):
        A.append(np.array([row(-u-v,0,2),row(v-u),row(-w)]))
        rhs.append(np.zeros(3))
        cones.append(clarabel.SecondOrderConeT(3))
    # Compact search set and an upper bound for the strict margin.
    A.append(np.array([row(z), *np.eye(n+2)[:n+1], row(z,0,1)]))
    rhs.append(np.r_[1.e4,np.zeros(n+1),1.])
    cones.extend([clarabel.SecondOrderConeT(n+2),clarabel.NonnegativeConeT(1)])
    st = clarabel.DefaultSettings()
    st.verbose = False
    st.max_threads = 2
    st.max_iter = 250
    sol = clarabel.DefaultSolver(sparse.csc_matrix((n+2,n+2)),row(z,0,-1),
                                 sparse.csc_matrix(np.vstack(A)),np.concatenate(rhs),cones,st).solve()
    return sol


def exact_farkas(ctx, eqs, mask, sign):
    sol = solve_dual(eqs,mask,sign)
    result = {"status":str(sol.status),"strict_margin":float(sol.x[-1]),
              "certified_binary64_input_cone":False}
    if sol.x[-1] <= 0 or str(sol.status) not in {"Solved","AlmostSolved"}:
        return result
    f = [Fraction(float(v)) for v in ctx["v_f0_f"]]
    y = [Fraction(float(v)).limit_denominator(10**25) for v in np.asarray(sol.x[:-2])*eqs["inv_c"]]
    if any(f):
        k = max(range(len(f)),key=lambda i:abs(f[i]))
        y[k] -= sum(a*b for a,b in zip(y,f))/f[k]
    def dot(row):
        return sum(v*Fraction(float(k)) for v,k in zip(y,row) if k)
    t = Fraction(float(sol.x[-2])).limit_denominator(10**18)
    pole,g,a,aa = map(lambda k:dot(ctx["v_"+k+"_f"]), ("pole","g0","a3","a3sq"))
    scalar = min(dot(row) for row in ctx["M_sc_raw"][mask[0]])
    mins = [None,None]
    for u,v,w in zip(*(ctx[k][mask[1]] for k in ("M_0p_raw","M_4p_raw","M_04_raw"))):
        x,z,h = dot(u),dot(v),dot(w)
        for j,xval in enumerate((min(x,z),4*x*z-h*h)):
            mins[j] = xval if mins[j] is None else min(mins[j],xval)
    verified = (sign*pole+t<0 and g<=0 and -aa>=0 and t>=0 and -4*aa*t>=a*a
                and scalar>=0 and all(x is None or x>=0 for x in mins)
                and sum(v*k for v,k in zip(y,f))==0)
    result.update(certified_binary64_input_cone=verified, exact_pole_plus_slack=str(sign*pole+t),
                  scalar_min=str(scalar),block_diagonal_min=str(mins[0]),
                  block_four_determinant_min=str(mins[1]), rational_dual=list(map(str,y)),slack=str(t))
    return result


def r8(module,esr,ctx):
    eqs = esr.equilibrate_system(ctx)
    ctx["_gate3_eq_full"] = eqs
    rows = []
    for b in (np.inf,35,40,42,45,50):
        keep = masks(module,ctx,b)
        weights = [v.astype(float) for v in keep]
        physical = module.sdp_solve(esr,ctx,*weights,objective="distance")
        inverse = module.sdp_solve(esr,ctx,*weights,-1.,objective="distance")
        exact0 = module.sdp_solve(esr,ctx,*weights,a3_fixed=0.)
        upper = module.sdp_solve(esr,ctx,*weights,objective="max_a3")
        row = {"b_D":None if np.isinf(b) else b,"n_scalar":int(keep[0].sum()),"n_blocks":int(keep[1].sum()),
               "physical_phase1":physical,"inverted_phase1":inverse,"fixed_a3_zero":exact0,
               "schur_upper":upper}
        if b in (40,45):
            if physical.get("rel_distance",0)>1e-4:
                row["physical_exact_farkas"] = exact_farkas(ctx,eqs,keep,1)
            if inverse.get("rel_distance",0)>1e-4:
                row["inverted_exact_farkas"] = exact_farkas(ctx,eqs,keep,-1)
        rows.append(row)
        print("R8", b, physical.get("rel_distance"),inverse.get("rel_distance"),flush=True)
    return {"systems":"Attack 1 R=8 coupled, p_max=.995, p_IR=.01, full equilibration once",
            "basis_equations":len(eqs["v_pole_s"]),"rows":rows}


def tracial_thermal(H,P,beta):
    eig,V = eigh(P)
    V = V[:,eig>.5]
    K = V.T@H@V
    e,W = eigh(K)
    basis = V@W
    r = basis.T@expm(-beta*H)@basis
    r /= np.trace(r)
    q = np.exp(-beta*e)
    q /= q.sum()
    residual = np.abs(eigh(r-np.diag(q),eigvals_only=True)).sum()/2
    rng = np.random.default_rng(15204)
    A,B = rng.normal(size=(2,len(e),len(e)))
    lhs = np.trace((np.exp(beta*e)[:,None]*r)@A@(np.exp(-beta*e)[:,None]*B))
    rhs = np.trace(r@B@A)
    states = rng.normal(size=(len(e),6))*np.exp(-e[:,None]*np.linspace(.1,1.2,6))
    return {"commutator_norm":float(np.linalg.norm(H@P-P@H)),
            "restricted_Gibbs_trace_distance":float(residual),
            "KMS_two_point_abs_residual":float(abs(lhs-rhs)),
            "reflection_gram_min_eigenvalue":float(eigh(states.T@states,eigvals_only=True)[0])}


def intersection(module,b=45):
    """One mask on direct-sum fibres indexed by (s,J), with multiplicity spaces."""
    max_spin = 27
    s_values = (.025,.04,1.)
    gb = module.gb_space(3)
    frame = gb["Q"]
    # Physical Gupta-Bleuler quotient retains the positive vacuum and removes nulls.
    tiny = frame.T@gb["J"]@frame
    g, basis = eigh(tiny)
    lift = frame@basis[:,g>1e-10]
    fibre = lift.T@gb["J"]@lift
    x,w = roots_legendre(160)
    tree = module.tree_partial_waves(max_spin)
    j = np.arange(max_spin+1)
    windows = [cut(s,j,b) for s in s_values]
    angular = [{l:int(p[l]) for l in range(10)} for p in windows]
    ward,_ = module.section_ward({str(s):a for s,a in zip(s_values,angular)})
    optical = [module.optical_defect(tree,(2*j+1)*p,x,w)["rel_defect"] for p in windows]
    # The extra positive two-level multiplicity makes the KMS test nontrivial
    # within each Casimir sector after quotienting Gupta-Bleuler nulls.
    mask = np.concatenate(windows)
    P = np.diag(np.repeat(mask,2).astype(float))
    levels = np.column_stack((.3+.025*np.tile(j,len(windows)),.65+.025*np.tile(j,len(windows)))).ravel()
    H = np.diag(levels)
    base = tracial_thermal(H,P,2.5)
    a,c = 2*np.flatnonzero(mask)[0],2*np.flatnonzero(~mask)[0]
    H[a,c] = H[c,a] = .26
    cross_band = tracial_thermal(H,P,2.5)
    return {"b_D":b,"s_values":s_values,"kept_J_max_by_s":[int(j[p][-1]) for p in windows],
            "lift":"Direct-sum model. Each corner band carries total J and an internal positive quotient. "
                   "No microscopic corner-to-scattering isometry is supplied by the baseline.",
            "optical_relative_residual":optical,"ward":ward,
            "projector_idempotence_max":float(np.max(abs(P@P-P))),
            "krein_slice_gram_eigenvalues":g.tolist(),
            "krein_quotient_gram_min":float(eigh(fibre,eigvals_only=True)[0]),
            "rotation_preserving":base,"mixed_band_negative_control":cross_band}


def boost(s,b=45):
    m = np.sqrt(s)
    j = 2
    x,w = roots_legendre(320)
    # Y20 in the relative momentum direction. Under a simultaneous z-backboost
    # the inverse image of the lab cosine is x/sqrt(gamma²(1-x²)+x²).
    rows = []
    for eta in (0.,.5,1.5,3.):
        ch,sh = np.cosh(eta),np.sinh(eta)
        total = m*np.array([ch,0.,0.,sh])
        # Two scalar particles of invariant mass m/4 and opposite CM 3-momenta.
        p_cm = np.sqrt((m/2)**2-(m/4)**2)
        p1 = np.array([(m/2)*ch,p_cm,0.,(m/2)*sh])
        p2 = np.array([(m/2)*ch,-p_cm,0.,(m/2)*sh])
        W = m*np.sqrt(j*(j+1))*np.array([sh,0.,0.,ch])
        s1 = (total[0]-total[3])*(total[0]+total[3])
        Wsq = -(W[3]-W[0])*(W[3]+W[0])
        d = np.sqrt(ch*ch*(1-x*x)+x*x)
        x0 = x/d
        jac = ch*ch/d**3
        psi_lab = np.sqrt(5/2)*eval_legendre(2,x0)*np.sqrt(jac)
        kept_lab = sum(float(np.dot(w,psi_lab*np.sqrt((2*l+1)/2)*eval_legendre(l,x))**2) for l in range(3))
        rows.append({"rapidity":eta,"mass_squared":s1,"pauli_lubanski_squared":Wsq,
                     "pair_total_error":float(np.linalg.norm(p1+p2-total)),
                     "b_exact_from_boost":float(2*np.sqrt(-Wsq/s1**2)),
                     "casimir_projected_weight":int(4*(-Wsq)/s1**2 <= b*b),
                     "invariant_spin_cutoff_J_le_2_weight":int(j<=2),
                     "equal_time_lab_orbital_l_le_2_weight":kept_lab,
                     "lab_angular_norm":float(w@(psi_lab*psi_lab))})
    return rows


def boost_masks(module,ctx,b):
    out = []
    for eta in (.5,1.5,3.):
        ch,sh = np.cosh(eta),np.sinh(eta)
        def one(meta):
            if meta[0] not in ("h0+","h0-","h4+","h4-","2x2"):
                return impacts(module,meta)<=b
            s,j = float(meta[1]),meta[2]
            ms = (np.sqrt(s)*(ch-sh))*(np.sqrt(s)*(ch+sh))
            ws = -s*j*(j+1)*(ch-sh)*(ch+sh)
            return 4*(-ws)<=b*b*ms*ms
        changed = [sum(bool(p)!=one(x) for x,p in zip(ctx[k],keep))
                   for k,keep in zip(("sc_metas","psd_metas"),masks(module,ctx,b))]
        out.append({"rapidity":eta,"changed_rows_scalar_blocks":changed,
                    "same_R8_cone_from_casimir_mask":not any(changed)})
    return out


def wall(kerr):
    cases = []
    for spin in (.3,.69,.9):
        th = kerr.kerr_thermo(spin)
        horizon = th["two_Omega_H_M"]
        kappa = th["kappa_H_M"]
        w220 = 1.5251-1.1568*(1-spin)**.1292
        detuned = w220-horizon
        choices = []
        for gain, rate_scale, delay in ((0.,1.,0.),(.35,1.,0.),(.8,.35,4.),(.35,1.,5.)):
            rate = rate_scale*kappa
            val = -gain*rate/(rate-1j*detuned)*np.exp(1j*detuned*delay)
            choices.append({"gain":gain,"width_over_kappa":rate_scale,"delay_M":delay,
                            "retarded_pole_imag_M":-rate,"omega_220_response":[val.real,val.imag],
                            "modulus_at_220":float(abs(val)),
                            "phase_at_220":float(np.angle(val)) if gain else None,
                            "detuning_half_power_M":rate if gain else None})
        cases.append({"spin":spin,"omega220_M":w220,"detuning_M":detuned,
                      "Boltzmann_flux_if_extra_response_assumption":float(np.exp(-2*np.pi*abs(detuned)/kappa)),
                      "responses":choices})
    return {"ancestry":"Gate 6 90ccf20 Kerr thermodynamics and frequency transfer convention.",
            "temperature_constraint":"G_less(omega)=exp(-beta*(omega-m*Omega_H))*G_greater(omega).",
            "mechanism":"Coupling strength, channel map, spectral density, reactive contact terms and the matching "
                        "surface or delay change the retarded boundary impedance at fixed thermal state and projector.",
            "choices":"Passive normalized amplitude family on the real line. No full Kerr feedback stability test.",
            "cases":cases,"unique_R":False}


def run(root,out):
    sources = {GATE3:["gate3_common.py","module2_positive_diamond_regulator.py"],GATE56:["kerr_track4.py"]}
    with load_sources(root,sources,["module2_positive_diamond_regulator","kerr_track4"]) as (module,kerr):
        esr,ctx = build_context(root,module)
        record = {"tree":r8(module,esr,ctx),"intersection":intersection(module),
                  "boost":{"kept_state":boost(1.),"rejected_state":boost(.01),
                           "tree_masks":boost_masks(module,ctx,45)},
                  "kerr":wall(kerr)}
        dump(out/"diamond_results.json",record)
    return record


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,default=None)
    parser.add_argument("--out",type=Path,default=HERE)
    args = parser.parse_args()
    run(args.root or repo(),args.out)
