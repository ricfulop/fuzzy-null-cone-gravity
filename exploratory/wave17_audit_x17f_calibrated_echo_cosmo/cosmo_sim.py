"""Independent Gaussian residual bootstrap and correlated corner score analysis.

The grid is a frozen numerical input. Only shared data with known coordinate
maps are coupled exactly. Other map-level overlaps are sensitivity scenarios.
"""
import argparse
from io import BytesIO
from zipfile import ZipFile

import numpy as np
from scipy.interpolate import make_interp_spline
from scipy.linalg import solve_triangular
from scipy.stats import beta, chi2, norm

from audit_io import CACHE, digest, load, pinned, save

SN_SAMPLES = ("DES-SN5YR","Pantheon+","Union3")
BLOCKS = {
    "g3000": ("plik","lowTT","lowEE","pr4a","pr4b","actplanck","camspec"),
    "g6400": ("actlite","plik_cut","lowTT","lowEE","actlens"),
}
COMBOS = {
    "C2": ("plik","lowTT","lowEE","pr4a"),
    "C3": ("plik","lowTT","lowEE","actplanck"),
    "C4": ("plik","lowTT","lowEE","pr4b"),
    "C5": ("camspec","lowTT","lowEE","pr4a"),
    "C6": ("actlite","plik_cut","lowTT","lowEE","actlens"),
}
NAMES = tuple(COMBOS)


class Grid:
    def __init__(self, key):
        path = CACHE / "cosmo" / f"grid_{key}.npz"
        self.sha256 = digest(path)
        assert self.sha256 == load("cosmo_grid_meta.json")[key]["grid_sha256"]
        with np.load(path, allow_pickle=False) as g:
            self.w0,self.wa = g["w0"],g["wa"]
            self.r,self.j = g["r0"],g["jac"]
            edges = np.r_[0,np.cumsum(g["sizes"])]
        self.k = (int(np.argmin(abs(self.w0+1))),int(np.argmin(abs(self.wa))))
        self.fields = {name:slice(a,b) for name,a,b in zip(BLOCKS[key]+("BAO",)+SN_SAMPLES+("priors",),edges[:-1],edges[1:])}

    def blocks(self, combo, sn):
        fields = COMBOS[combo] + ("BAO",sn,"priors")
        cols = slice(None) if combo in ("C5","C6") else slice(0,8)
        indices = {}
        edge = 0
        for name in fields:
            n = self.fields[name].stop-self.fields[name].start
            if name=="priors" and combo!="C5":
                n=1
            indices[name]=slice(edge,edge+n)
            edge+=n
        rows = np.concatenate([np.arange(self.fields[n].start,self.fields[n].start+s.stop-s.start)
                               for n,s in indices.items()])
        return self.r[...,rows], self.j[...,rows,cols], indices

    def weights(self, pts):
        w0 = make_interp_spline(self.w0,np.eye(len(self.w0)))(pts[:,0])
        wa = make_interp_spline(self.wa,np.eye(len(self.wa)))(pts[:,1])
        return (w0[:,:,None]*wa[:,None,:]).reshape(len(pts),-1)


def probability(count, n):
    lo = beta.ppf(.025,count,n-count+1) if count else 0.
    hi = beta.ppf(.975,count+1,n-count) if count<n else 1.
    return {"exceedances":int(count),"n":int(n),"p":(int(count)+1)/(int(n)+1),
            "p95":[float(lo),float(hi)]}


def grid_bootstrap(grid, n, q_obs, nonlinear_data=None):
    r,j,_ = grid.blocks("C4","Union3")
    k = grid.k
    ncoord = r.shape[-1]
    qa = np.linalg.qr(j)[0]
    at_lambda = r[k]-qa[k]@(qa[k].T@r[k])
    r = r.reshape(-1,ncoord)
    bases = qa.reshape(len(r),ncoord,-1)
    base = r-at_lambda
    # Observed and null data use the same nuisance projections at every node.
    obs_profile = r - np.einsum("nki,ni->nk",bases,np.einsum("nki,nk->ni",bases,r))
    d = base - np.einsum("nki,ni->nk",bases,np.einsum("nki,nk->ni",bases,base))
    squared = np.sum(d*d,axis=1)
    qflat = bases.transpose(0,2,1).reshape(-1,ncoord)
    fine = np.array([(a,b) for a in np.round(np.linspace(-1.3,-.55,76),6)
                     for b in np.round(np.linspace(-1.95,.75,109),6) if a+b<=-.02+1e-12])
    face = np.concatenate([np.column_stack([np.linspace(-1,-.55,181),np.linspace(0,-.45,181)]),
                           np.column_stack([np.full(121,-1),np.linspace(0,.75,121)])])
    non = np.vstack([fine[(fine[:,0]>=-1)&(fine.sum(axis=1)>=-1-1e-12)],face])
    wf,wn = grid.weights(fine),grid.weights(non)
    f_obs,n_obs = wf @ np.sum(obs_profile**2,axis=1), wn @ np.sum(obs_profile**2,axis=1)
    rng = np.random.default_rng(184337)
    samples = np.empty(n)
    closest = (np.inf,None)
    for start in range(0,n,250):
        eps = rng.standard_normal((min(250,n-start),ncoord)).T.copy()
        # Projection of one simulated residual draw into each node's nuisance space.
        projection = (qflat @ eps).reshape(len(r),-1,eps.shape[-1])
        val = squared[:,None] - 2*d @ eps - np.sum(projection**2,axis=1)
        vf,vn = wf @ val,wn @ val
        min_f,min_n = vf.min(axis=0),vn.min(axis=0)
        q = np.maximum(0,min_n-min_f)
        samples[start:start+len(q)] = q
        i = int(np.argmin(abs(q-q_obs)))
        if abs(q[i]-q_obs)<closest[0]:
            closest = (abs(q[i]-q_obs), (eps[:,i]+at_lambda, float(q[i]), fine[vf[:,i].argmin()],
                                         non[vn[:,i].argmin()]))
    if nonlinear_data is not None:
        np.savez(nonlinear_data,shift=closest[1][0],q=closest[1][1],de_cpl=closest[1][2],de_np=closest[1][3])
    return {"p_at_independent_Q":probability(np.sum(samples>=q_obs),n),"observed_Q_from_grid":float(n_obs.min()-f_obs.min()),
            "threshold_Q":q_obs,"seed":184337,"conditional_on":"registered Gaussian residual grid, Lambda corner",
            "selected_tail_draw_Q":closest[1][1]}


def coefficients(grid, combo, sn):
    r,j,slices = grid.blocks(combo,sn)
    i,k = grid.k
    deriv_w0 = (r[i+1,k]-r[i-1,k])/(grid.w0[i+1]-grid.w0[i-1])
    deriv_wa = (r[i,k+1]-r[i,k-1])/(grid.wa[k+1]-grid.wa[k-1])
    dq = np.column_stack([deriv_w0-deriv_wa,deriv_wa])
    nuisance = np.linalg.qr(j[i,k])[0]
    efficient = dq - nuisance @ (nuisance.T @ dq)
    return efficient,slices


def plik_cut_map():
    """Map unit covariance plik-lite full residual noise to cut residual noise."""
    with ZipFile(pinned("plik_lite_cobaya")) as z:
        top = np.loadtxt(BytesIO(z.read("blmax.dat"))) + 30
        raw = np.frombuffer(z.read("c_matrix_plik_v22.dat"),dtype="<f8",offset=4,count=613**2).reshape(613,-1)
    cov = np.tril(raw)+np.tril(raw,-1).T
    keep = np.concatenate([np.flatnonzero(top[:215]<=1000),215+np.flatnonzero(top[:199]<=600),
                           414+np.flatnonzero(top[:199]<=600)])
    return solve_triangular(np.linalg.cholesky(cov[np.ix_(keep,keep)]),np.linalg.cholesky(cov)[keep],lower=True)


def score_covariance(eff, cut_map, act_bins, rho):
    # For hypothetical unknown overlaps, align two orthonormal score directions
    # with a common sky latent. Exact shared blocks still use raw coordinate maps.
    basis_full = np.linalg.qr(eff["C2"][0][eff["C2"][1]["plik"]])[0]
    basis_high = np.linalg.qr(basis_full - cut_map.T @ (cut_map @ basis_full))[0]
    lens_basis = np.linalg.qr(eff["C2"][0][eff["C2"][1]["pr4a"]])[0]
    dimension = {}
    embeddings = {}
    for combo,(score,slices) in eff.items():
        entries = {}
        for name,s in slices.items():
            value = score[s]
            tag = "pr4" if name in ("pr4a","pr4b") else name
            if name=="plik_cut":
                entries["plik"] = entries.get("plik",0) + cut_map.T @ value
            elif name=="actlens":
                entries["act_lens_data"] = value
            elif name in ("camspec","actlite","actplanck"):
                is_lens = name=="actplanck"
                if is_lens:
                    # The joint Cholesky starts with the same ACT covariance
                    # as the ACT-only product, up to Hartlap rescaling.
                    entries["act_lens_data"] = value[:act_bins]
                    value = value[act_bins:]
                common_tag = "pr4" if is_lens else "plik"
                common_basis = lens_basis if is_lens else basis_high if name=="actlite" else basis_full
                own_basis = np.linalg.qr(value)[0]
                projected = own_basis.T @ value
                shared = np.sqrt(rho)*common_basis@projected
                entries[common_tag] = entries.get(common_tag,0) + shared
                # The independent part supplies the remaining variance in each score mode.
                entries[tag] = value - (1-np.sqrt(1-rho))*own_basis@projected
            elif name=="priors":
                entries["planck_cal"] = value[:1]
                if len(value)>1:
                    entries["camspec_cal"] = value[1:]
            else:
                entries[tag] = value
        embeddings[combo]=entries
        for tag,mat in entries.items():
            if tag in dimension and dimension[tag]!=len(mat):
                raise ValueError(tag)
            dimension[tag]=len(mat)
    all_rows = np.concatenate([np.vstack([embeddings[c].get(tag,np.zeros((n,2))) for tag,n in dimension.items()])
                               for c in NAMES],axis=1)
    return all_rows.T @ all_rows


def corner_geometry(fisher):
    final = np.linalg.inv(fisher)
    angle = np.arccos(np.clip(fisher[1,0]/np.sqrt(fisher[0,0]*fisher[1,1]),-1,1))
    wt2 = (np.pi-angle)/(2*np.pi)
    def tail(q):
        return .5*chi2.sf(q,1)+wt2*chi2.sf(q,2)
    return final,tail


def joint(grid_a,grid_b,sn,n):
    cut = plik_cut_map()
    with np.load(pinned("act_dr6_lens_compact"), allow_pickle=False) as act:
        act_bins = len(act["data_act"])
        assert np.array_equal(act["cov_act"],act["cov_actplanck"][:act_bins,:act_bins])
    eff={c:coefficients(grid_b if c=="C6" else grid_a,c,sn) for c in NAMES}
    supplement = load("cosmo_calibration_supplement.json")
    p_marg = np.array([supplement[f"{c}|{sn}"]["full_box"]["Q_exact"]["p"] for c in NAMES])
    x = min(p_marg)
    rng = np.random.default_rng(570079)
    e = rng.standard_normal((n,2*len(NAMES)))
    out={"marginal_minimum_200k":float(x),"combination":NAMES[int(p_marg.argmin())],
         "bounds_at_point_estimates":[float(x),float(min(1,x*len(NAMES)))],"scenarios":{}}
    for rho in (0.,.5,.9):
        joint_cov = score_covariance(eff,cut,act_bins,rho)
        diag = np.sqrt(np.diag(joint_cov))
        assert np.linalg.eigvalsh(joint_cov).min()>-1e-7
        draws=e @ np.linalg.cholesky(joint_cov).T
        p = np.empty((len(draws),len(NAMES)))
        for i,c in enumerate(NAMES):
            efficient,_ = eff[c]
            fisher = efficient.T@efficient
            assert np.allclose(fisher,joint_cov[2*i:2*i+2,2*i:2*i+2],atol=1e-7)
            inv, tail = corner_geometry(fisher)
            score = draws[:,2*i:2*i+2]
            best = score @ inv
            gain = np.einsum("ni,ni->n",best,score)
            rays = np.max(np.maximum(score,0)**2/np.diag(fisher),axis=1)
            q = np.where(np.all(best>=0,axis=1),0,np.maximum(0,gain-rays))
            p[:,i]=np.where(q>0,tail(q),1.)
        min_p = p.min(axis=1)
        result = probability(np.sum(min_p<=x),n)
        without_c3 = np.delete(p,NAMES.index("C3"),axis=1).min(axis=1)
        result["familywise_without_C3"] = probability(np.sum(without_c3<=x),n)
        result["equivalent_one_sided_z"] = float(norm.isf(result["p"]))
        result["equivalent_one_sided_z95"] = [float(norm.isf(k)) for k in result["p95"][::-1]]
        result["size_of_nominal_any_one_rule"]=probability(np.sum(min_p<=.00135),n)
        result["tail_indicator_correlation_at_observed_marginal_p"] = np.corrcoef((p<=x).T).tolist()
        result["score_correlation"] = (joint_cov/diag[:,None]/diag[None,:]).tolist()
        result["single_combination_sizes_at_observed_marginal_p"] = np.mean(p<=x,axis=0).tolist()
        result["threshold_for_familywise_0p00135"] = float(np.quantile(min_p,.00135))
        out["scenarios"][str(rho)]=result
    return out


def main():
    args=argparse.ArgumentParser()
    args.add_argument("--bootstrap",type=int,default=20000)
    args.add_argument("--joint",type=int,default=1000000)
    args.add_argument("--tail-draw")
    args.add_argument("--joint-only",action="store_true")
    opt = args.parse_args()
    a,b=Grid("g3000"),Grid("g6400")
    from audit_handoff import read
    if opt.joint_only:
        previous=read("cosmo_sim_audit.json")
        assert previous["input_grid_sha256"]=={"g3000":a.sha256,"g6400":b.sha256}
        boot=previous["C4_Union3_corner_bootstrap"]
    else:
        boot=grid_bootstrap(a,opt.bootstrap,read("c4_fit_audit.json")["Q"],opt.tail_draw)
    out={"input_grid_sha256":{"g3000":a.sha256,"g6400":b.sha256},
         "C4_Union3_corner_bootstrap":boot,"families":{}}
    print("bootstrap",boot,flush=True)
    save("cosmo_sim_audit.json",out)
    for sn in SN_SAMPLES:
        out["families"][sn]=joint(a,b,sn,opt.joint)
        print(sn,[(k,v["p"]) for k,v in out["families"][sn]["scenarios"].items()],flush=True)
        save("cosmo_sim_audit.json",out)


if __name__=="__main__":
    main()
