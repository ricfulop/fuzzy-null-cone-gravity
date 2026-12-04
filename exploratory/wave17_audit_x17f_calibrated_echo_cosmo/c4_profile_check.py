"""Compare the grid nuisance profile with direct CAMB fits at decisive points."""
import json

import numpy as np

from audit_io import HERE, load, save
from c4_fit import C4, fit
from cosmo_sim import Grid


def main():
    grid = Grid("g3000")
    reference = json.loads((HERE/"c4_fit_audit.json").read_text())
    r, j, _ = grid.blocks("C4","Union3")
    shape = r.shape
    residuals = r.reshape(-1,shape[-1])
    jacobians = j.reshape(-1,shape[-1],j.shape[-1])
    node_norm = []
    for v,h in zip(residuals,jacobians):
        q = np.linalg.qr(h)[0]
        u = v-q@(q.T@v)
        node_norm.append(float(u@u))
    node_norm = np.array(node_norm)
    comparison = {}
    for model, f in reference["fits"].items():
        weight = grid.weights(np.array([f["w0_wa"]]))[0]
        profiled = float(weight @ node_norm)
        comparison[model] = {"w0_wa":f["w0_wa"],"linear_profile_chi2":profiled,
                             "full_reprofile_chi2":f["chi2"],"linear_minus_full":profiled-f["chi2"],
                             "full_A_L":f["A_L"]}
    out = {"observed":comparison,"observed_at_exact_fit_coordinates_delta_Q":(
        comparison["nonphantom"]["linear_minus_full"] - comparison["CPL"]["linear_minus_full"])}
    save("c4_profile_audit.json",out)
    tailfile = HERE/".snapshot"/"selected_tail.npz"
    like = C4()
    with np.load(tailfile,allow_pickle=False) as tail:
        shift,q = tail["shift"],float(tail["q"])
        de = {"CPL":tail["de_cpl"],"nonphantom":tail["de_np"],"LCDM":np.array([-1.,0.])}
    expansion = load("cosmo_grid_meta.json")["g3000"]
    tail_fits = {}
    for model, pt in de.items():
        weight = grid.weights(pt[None,:])[0]
        h = (weight @ jacobians.reshape(len(weight),-1)).reshape(jacobians.shape[1:])
        v = weight @ residuals
        delta = np.linalg.lstsq(h,shift-v,rcond=None)[0]
        origin = (np.array(expansion["slow_at_Lambda"]) + (pt[0]+1)*np.array(expansion["slope_w0"])
                  + pt[1]*np.array(expansion["slope_wa"]))
        coords = [pt[0]+1,max(0.,sum(pt)+1)] if model=="nonphantom" else pt
        initial = np.r_[np.r_[origin, expansion["fast"]["A_planck"]]+delta,coords]
        result = fit(like,model,initial=initial,data_shift=shift,max_nfev=18)
        # Compare the Lambda point itself as well as the two free-w minima.
        tail_fits[model] = result
        print(model, result, flush=True)
        out["tail_draw"] = {"grid_Q":q,"fits":tail_fits}
        save("c4_profile_audit.json",out)
    exact_q = tail_fits["nonphantom"]["chi2"] - tail_fits["CPL"]["chi2"]
    out["tail_draw"]["full_Q"] = exact_q
    out["tail_draw"]["full_minus_grid_Q"] = exact_q-q
    save("c4_profile_audit.json",out)


if __name__=="__main__":
    main()
