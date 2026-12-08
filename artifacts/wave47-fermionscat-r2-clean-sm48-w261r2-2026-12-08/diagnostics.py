"""Independent boundary probes and a decomposition of the hybrid J=2 dip."""
import json

import numpy as np
from scipy.optimize import brentq

from model import (
    B, C, MP_GEV, M_SMG, MU2, angle_rule, kernel_parts, polynomial,
    smeared_uv, wigner_d_table, blocks, scores, waves,
)
from sweep import compare
from eft import ROOT

X = (M_SMG/MP_GEV)**2


def dip(alpha=1.03):
    th, omt, w = angle_rule(alpha, 1)
    s,t,u = alpha,-alpha*th,-alpha*omt
    uv = smeared_uv(alpha,th,omt,"c",beta0=0.4,n_node=48)
    _,box,contact,_ = kernel_parts(s,t,u,uv,C)
    d2 = wigner_d_table(0,0,4,th,omt)[4]
    projector = w*d2/(64*np.pi)
    parts = {
        "smeared_tree_uv": float(projector @ (X*s**4*uv["f_uv"].imag)),
        "regulated_box": float(projector @ (X*X*s**4*box.imag)),
        "photon_diagonal_contact": float(projector @ (X*75/8*s*s*contact.imag)),
        "parity_off_diagonal": float(projector @ (X*75/8*.2*(-s*t-s*u-t*u)*contact.imag)),
    }
    base = sum(value for name,value in parts.items() if name != "parity_off_diagonal")
    off_diagonal = parts["parity_off_diagonal"]
    return {"alpha":alpha,"parts":parts, "parity_eigenvalues":[base-off_diagonal,base+off_diagonal],
            "without_photon_contact":parts["smeared_tree_uv"]+parts["regulated_box"]}


def a3g(mechanism, dense_rows):
    prior = ROOT/"exploratory/wave25_A3g_hpsi_allspin_bmax_corridor/a3g_handoff.json"
    record = json.loads(prior.read_text())
    cap = int(record["a5_c3_pending_channel_certificate"]["per_mir_scheme"]["1e-6"]["b_tilde_max_binding"])
    lo = 1.0 if mechanism == B else .85
    headroom = 60/np.sqrt(lo)
    exponents = {}
    for channel in ("hpsi_32","hpsi_52"):
        vals = []
        for a in (15.,35.):
            th = .5/a
            data = smeared_uv(a,[th],[1-th], "b" if mechanism==B else "c", n_node=40)
            s,t,u = a,-.5,.5-a
            p = polynomial(channel,s,-t,-u)
            _,box,_,_ = kernel_parts(s,np.array([t]),np.array([u]),data,mechanism)
            vals.append(abs(p*(1/(s*t*u)+data["f_uv"][0]+X*box[0])))
        exponents[channel] = float(np.log(vals[1]/vals[0])/np.log(35/15))
    violations = sum(
        name.startswith("hpsi") and twice_j <= 59
        for row in dense_rows if row["alpha"] <= 36.5
        for key in ("linear_failures","nonlinear_failures") for name,twice_j,*_ in row[key]
    )
    return {"handoff_cap":cap,"max_test_b_tilde":float(headroom),"extended_b_tilde":float(80/np.sqrt(lo)),"exponents_15_to_35_at_t_minus_half":exponents,
            "A3g_test_max_twoJ":59,"subbreakdown_resolved_violations":violations,
            "passes":headroom<cap and max(exponents.values())<2 and violations==0}


def run():
    from pathlib import Path
    here = Path(__file__).resolve().parent/"results"
    details = {}
    highspin = {}
    for mech,key in ((B,"b"),(C,"c")):
        dense = json.loads((here/f"dense_{key}.json").read_text())
        details[mech] = a3g(mech,dense["rows"])
        high_rows = [(r["alpha"],hit) for r in dense["rows"] for hit in r["nonlinear_failures"] if hit[1] >= 70]
        first_alpha, hit = high_rows[0]
        min_j_at_onset = min(v[1] for a,v in high_rows if a == first_alpha)
        anchors = []
        for a in (first_alpha,36.69):
            finer = {(name,j):scores(X*t[0]+X*X*t[1])[1] for name,j,t in blocks(waves(a,mech,2))}
            anchors.append({"alpha":a,"high_spin_minimum":float(min(v for (name,j),v in finer.items() if j>=70)),
                            "first_detection_block_and_twoJ":hit[:2],
                            "same_mode":float(finer[tuple(hit[:2])])})
        highspin[mech] = {"first_resolved_high_spin_alpha":first_alpha,
                          "minimum_twoJ_at_first_high_spin_failure":min_j_at_onset,"finer_checks":anchors}
    # Compare at the published audit anchor, and at the new earlier bracket,
    # using the audit's independent amplitude assembly at its native resolution.
    from w46_amp import MECH
    from w46_pw import evaluate_alpha_variants
    native = []
    for mech,config in zip((B,C),MECH.values()):
        for a in (31.5,32.0,36.69):
            variants = evaluate_alpha_variants(a,config,X,("lane","repaired"))
            for label,result in variants.items():
                negative = [(name,j,v["nl"]) for name,series in result["blocks"].items()
                            for j,v in series.items() if j >= 70 and v["nl"] < -10*v["err_nl"]]
                native.append({"mechanism":mech,"alpha":a,"phase_convention":label,
                               "resolved_negative_count":len(negative),
                               "lowest_twoJ":min((j for _,j,_ in negative), default=None)})
    # Refine the low-spin near-threshold root of the weakest T matrix.
    def min_ir(r):
        return min(v[1] for _,_,v,_ in compare(r*MU2,B,8))
    root = brentq(min_ir, 4.0001, 5, xtol=1e-11)
    return {"hybrid_dip":dip(),"A3g":details,"high_spin":highspin,"audit_crosscheck":native,"b_near_IR_sample_root_s_over_mu2":root,
            "UV_spectral_support":{"first_threshold":1,"n_level_interval":"[n, 2n]",
                                   "edges_are_quadratic_zeros":True,
                                   "box_subtraction_limit_at_minus_one_finite":True}}


if __name__ == "__main__":
    print(json.dumps(run(),indent=2,sort_keys=True,allow_nan=False))
