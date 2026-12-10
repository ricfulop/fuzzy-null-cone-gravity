"""Dimension-four charm and CKM perturbations in the enlarged scalar/Yukawa system."""
from math import log, pi, sqrt

import numpy as np

from coupled_flow import MP, record_state, shoot
from decay_audit import GF
from mv_betas import LOOP, raw_betas

# These broad normalizations are the comparison values used for the audit,
# in GeV^-2, at matching. Running/bag corrections are separate from the
# statement about the size of the newly induced tree-level operators.
LR_REFERENCE = {"K0":1e-16,"Bd":1e-13,"Bs":1e-12,"D0":(3e7)**-2}


def alpha_s(mu):
    thresholds = [91.1876,4.18,1.273]
    inverse = 1/0.1180
    for top,bottom,n in ((thresholds[0],thresholds[1],5),(thresholds[1],thresholds[2],4)):
        if mu >= bottom:
            return 1/(inverse+(11-2*n/3)*log(mu/top)/(2*pi))
        inverse += (11-2*n/3)*log(bottom/top)/(2*pi)
    return 1/inverse


def yc_mt():
    return sqrt(2)*1.273/246.22*(alpha_s(4.18)/alpha_s(1.273))**(12/25)*(
        alpha_s(172.57)/alpha_s(4.18))**(12/23)


def threshold_segment(trajectory,mass):
    t = log(mass)
    return next((model,sol) for model,sol in reversed(trajectory) if sol.t[0]-1e-9 <= t <= sol.t[-1]+1e-9)


def y_matrix(model,state,scalar,left,right):
    def get(i,j):
        indices = model.y_alias.get((scalar,i,j))
        if indices is None:
            return 0j
        return state.get(indices[0],0)+1j*state.get(indices[1],0)
    return np.array([[get(i,j) for j in right] for i in left],complex)


def light_basis(m0):
    left,sv,right = np.linalg.svd(m0)
    order = np.argsort(sv)
    return left[:,order], right.conj().T[:,order]


def flavour_at(segments,card,row):
    masses = {"A":card["M_Phi1"],"B":card["M_Phi2"]}
    columns = {"u":("uR","cR","tR"),"d":("dR","sR","bR")}
    rows = ("u","c","t")
    output = {}
    for field,mass in masses.items():
        m,sol = threshold_segment(segments,mass)
        state = record_state(segments,log(mass))
        m_h_phi = complex(state.get(f"mH{field}_r",0),state.get(f"mH{field}_i",0))
        shifts = {}
        ratios = {}
        for charge, cols in columns.items():
            H = y_matrix(m,state,"H",rows,cols)
            phi = y_matrix(m,state,field,rows,cols)
            # First-order scalar rotation before diagonalising the light quarks.
            angle = m_h_phi/(mass*mass)
            left,right = light_basis(H-angle.conjugate()*phi)
            heavy = left.conj().T@(phi+angle*H)@right
            patterns = {"D0":(0,1)} if charge=="u" else {"K0":(0,1),"Bd":(0,2),"Bs":(1,2)}
            for name,(i,j) in patterns.items():
                val = abs(heavy[i,j]*heavy[j,i].conjugate())/(mass*mass)
                ratios[name] = val/LR_REFERENCE[name]
                shifts[name] = val
        yf,_ = m.embed(sol.sol(log(mass)),compressed=True)
        tr = np.einsum("aij,bij,i->ab",yf,yf.conj(),m.colour_weights).real/LOOP
        gamma_mix = float(np.linalg.norm(tr[np.ix_(m.labels["H"],m.labels[field])],ord=2))
        output[field] = {"mass_mixing_GeV2":abs(m_h_phi),"mass_mixing_angle":abs(m_h_phi)/(mass*mass),
                         "kinetic_mixing_anomalous_dimension":gamma_mix,"tree_C4_GeV_m2":shifts,
                         "tree_C4_reference_ratios":ratios}
    pivot = 1e13
    model,sol = threshold_segment(segments,pivot)
    state = record_state(segments,log(pivot))
    yh = y_matrix(model,state,"H",rows,columns["u"])
    yd = y_matrix(model,state,"H",rows,columns["d"])
    leu,_ = light_basis(yh)
    led,_ = light_basis(yd)
    vw = 246.22/sqrt(2)
    D,Q = row["M_D"],row["M_Q"]
    md = np.zeros((5,5),complex)
    md[:3,:3] = vw*yd
    md[:3,3:] = vw*y_matrix(model,state,"H",rows,("d1R","d2R"))
    md[3:,3:] = np.eye(2)*D
    mu = np.zeros((5,5),complex)
    mu[:3,:3] = vw*yh
    mu[3:,:3] = vw*y_matrix(model,state,"H",("q1","q2"),columns["u"])
    mu[3:,3:] = np.eye(2)*Q
    Ud, _ = light_basis(md)
    _, Uu = light_basis(mu)
    xd = Ud[3:,:3].conj().T@Ud[3:,:3]
    xu = Uu[3:,:3].conj().T@Uu[3:,:3]
    gl,gr = -0.5+0.23129/3,0.23129/3
    rb = 0.21629
    bound = 0.00132/abs(rb*(1-rb)*2*gl/(gl*gl+gr*gr))
    output["Z_mix"] = {"scale_GeV":pivot,
        "bounds_ratios": {"K0":float(abs(xd[0,1])/1.5e-4), "Bd":float(abs(xd[0,2])/4e-4),
                          "Bs":float(abs(xd[1,2])/2e-3),"D0":float(abs(xu[0,1])/1e-4),
                          "Rb":float(abs(xd[2,2])/(2*bound))},
        "C1_D0_GeV_m2":float(GF/sqrt(2)*abs(xu[0,1])**2),
        "Vus_at_scale":float(abs((leu.conj().T@led)[0,1])),
        "Vcb_at_scale":float(abs((leu.conj().T@led)[1,2])),
    }
    return output


def evaluate(card,control):
    guess = (log(control["M_D"]),log(control["M_U"]))
    seed = yc_mt()
    row, paths = shoot(card,guess=guess,charm_seed=seed,tol=6e-9,knots=96)
    records = {}
    for probe in (card["M_Phi2"], 1e11, row["M_U"], MP):
        t = log(probe)
        state=record_state(paths,t)
        m,sol=threshold_segment(paths,probe)
        vector=sol.sol(t)
        loops=raw_betas(m,vector[:3],*m.embed(vector),dense=True)
        residuals=[]
        for _,y,q in loops:
            y_hat,q_hat=m.embed(m.project(np.zeros(3),y,q))
            diff=q-q_hat
            diff[(-1,)*4]=0
            residuals.append([float(abs(y-y_hat).max()),float(abs(diff).max())])
        records[str(probe)] = {"basis_coordinates":len(m.names),
                               "lH3B":abs(complex(state.get("lH3B_r",0),state.get("lH3B_i",0))),
                               "mHB_GeV2":abs(complex(state.get("mHB_r",0),state.get("mHB_i",0))),
                               "loop_projection_residuals":residuals}
    keys=("M_U","min_lambda_H","min_unit_sphere_V4_lower_bound")
    return {"input_yc_mt":seed,"coupled_row":row,"relative_shifts":{k:row[k]/control[k]-1 for k in keys},
            "spurion_probes":records,"fcnc":flavour_at(paths,card,row),
            "scope":"Coupled two-loop central perturbation with SM quark Yukawas and scalar/doublet mixing"}
