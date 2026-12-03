"""Convert the ACT DR6 CMB-only SACC file to plain arrays with the official `sacc` reader (run once, isolated env).

usage: uv run --isolated --no-project --python 3.12 --with sacc==2.4 --with numpy python -I act_lite_to_npz.py <fits> <out.npz>
Follows act_dr6_cmbonly.py (DR6-ACT-lite 627aeaf): TT, TE, EE spectra, ell cuts [600, 6500], bandpower windows.
"""
import sys

import numpy as np
import sacc

s = sacc.Sacc.load_fits(sys.argv[1])
pol_dt = {"t": "0", "e": "e", "b": "b"}
out = {"covmat": np.asarray(s.covariance.covmat, float)}
meta = []
idx_max = 0
for pol in ("TT", "TE", "EE"):
    p1, p2 = pol.lower()
    dt = f"cl_{pol_dt[p1]}{pol_dt[p2]}"
    for tr1, tr2 in s.get_tracer_combinations(dt):
        ls, mu, ind = s.get_ell_cl(dt, tr1, tr2, return_ind=True)
        mask = (ls >= 600) & (ls <= 6500)
        k = len(meta)
        out[f"cut_{k}"] = ind[~mask]
        if mask.any():
            w = s.get_bandpower_windows(ind[mask])
            out[f"idx_{k}"] = ind[mask]
            out[f"spec_{k}"] = mu[mask]
            out[f"ell_{k}"] = ls[mask]
            out[f"wvalues_{k}"] = np.asarray(w.values)
            out[f"wweight_{k}"] = np.asarray(w.weight)
            idx_max = max(idx_max, int(ind.max()))
        meta.append(f"{pol}|{tr1}|{tr2}")
out["meta"] = np.array(meta)
out["n_data"] = np.array(idx_max + 1)
np.savez(sys.argv[2], **out)
print(meta, out["covmat"].shape)
