"""Audit X19F CAMB path (fresh code; same physical settings as the Track 17F fits: PPF dark energy,
mnu = 0.06 eV, nnu = 3.044, theta_MC input). Writes prediction_camb.json.

Run with: uv run --isolated --no-project --with camb==2.0.5 --with numpy==2.3.4 --with scipy==1.16.2 python -I camb_path.py
"""
import json
import sys
from math import exp, sqrt
from pathlib import Path

import camb
import numpy as np

ROOT = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT))
import bao_core as bc  # noqa: E402
PARAMS = ("ombh2", "omch2", "theta100")
STEPS = (0.05, 0.1, 0.2, 0.5)


def results(p, w0=-1.0, wa=0.0):
    cp = camb.CAMBparams()
    cp.set_dark_energy(w=w0, wa=wa, dark_energy_model="ppf")
    cp.set_cosmology(ombh2=p["ombh2"], omch2=p["omch2"], cosmomc_theta=p["theta100"] / 100.0, mnu=0.06,
                     nnu=3.044, tau=p.get("tau", 0.0544), theta_H0_range=[30, 120])
    cp.InitPower.set_params(As=exp(p.get("logA", 3.044)) * 1e-10, ns=p.get("ns", 0.9649))
    return camb.get_background(cp)


def vector(res, z, kind):
    rd = res.get_derived_params()["rdrag"]
    out = []
    for zz, kk in zip(z, kind):
        dm = float(res.comoving_radial_distance(zz))
        dh = bc.C_KMS / float(res.hubble_parameter(zz))
        out.append({"DM_over_rs": dm, "DH_over_rs": dh, "DV_over_rs": (zz * dm * dm * dh) ** (1 / 3)}[kk] / rd)
    return np.array(out)


def point(p, z, kind, w0=-1.0, wa=0.0):
    res = results(p, w0, wa)
    d = res.get_derived_params()
    return {"vector": vector(res, z, kind).tolist(), "H0": float(res.Params.H0), "rdrag": float(d["rdrag"]),
            "omegam": float(res.Params.omegam), "omnuh2": float(res.Params.omnuh2)}


def main():
    z, y2, kind, c2 = bc.load_dr2()
    i = bc.target_index(z, kind)
    cov = bc.planck_covmat()
    sig = np.sqrt(np.diag(cov))
    center = dict(bc.PLANCK_TABLE2_MEANS)
    base = point(center, z, kind)
    mu = np.array(base["vector"])
    jac = {}
    for step in STEPS:
        cols = []
        for k, (name, s) in enumerate(zip(PARAMS, sig)):
            hp = {**center, name: center[name] + step * s}
            hm = {**center, name: center[name] - step * s}
            cols.append((vector(results(hp), z, kind) - vector(results(hm), z, kind)) / (2 * step * s))
        jac[step] = np.column_stack(cols)
    # Richardson extrapolation from the 0.1 and 0.2 sigma central differences (O(h^2) error).
    jr = (4 * jac[0.1] - jac[0.2]) / 3
    sigma_by_step = {str(s): float(sqrt(jac[s][i] @ cov @ jac[s][i])) for s in STEPS}
    # (w0, wa) derivatives at fixed (ombh2, omch2, theta_MC) about LCDM; wa one-sided-safe central
    # differences with |dw| = 0.02 keep w0 + wa < 0 (CAMB raises for w > 0 at high z).
    dw = 0.02
    jw = np.column_stack([
        (vector(results(center, -1.0 + dw, 0.0), z, kind) - vector(results(center, -1.0 - dw, 0.0), z, kind)) / (2 * dw),
        (vector(results(center, -1.0, dw), z, kind) - vector(results(center, -1.0, -dw), z, kind)) / (2 * dw),
    ])
    target_sigma = float(sqrt(jr[i] @ cov @ jr[i]))
    fits = json.loads((ROOT / "inputs/wave17f_cosmo_fit_results.json").read_text())
    labels = ["ombh2", "omch2", "theta100", "tau", "logA", "ns", "A_L"]
    cpl, lcdm_c4 = {}, {}
    for sn in ("DES-SN5YR", "Pantheon+", "Union3"):
        entry = fits[f"C4|{sn}|AL_free=True"]
        for model, store in (("CPL", cpl), ("LCDM", lcdm_c4)):
            e = entry[model]
            slow = dict(zip(labels, e["slow"])) if isinstance(e["slow"], list) else dict(e["slow"])
            w0, wa = e["w0_wa"] if e.get("w0_wa") is not None else (-1.0, 0.0)
            pt = point(slow, z, kind, w0, wa)
            pt.update({"w0_wa": [w0, wa], "slow": slow, "chi2_total": e["chi2"],
                       "chi2_BAO_17F": e["components"]["BAO"], "derived_17F": e["derived"]})
            store[sn] = pt
    out = {
        "schema": "x19f_camb_path_v1",
        "camb_version": camb.__version__,
        "settings": "PPF dark energy, mnu=0.06 eV (one massive eigenstate, degenerate), nnu=3.044, cosmomc_theta input",
        "planck_center": center,
        "planck_marginal_sigma_chain_covmat": dict(zip(PARAMS, sig.tolist())),
        "planck_covariance": cov.tolist(),
        "dr2_layout": {"z": z.tolist(), "kind": kind, "target_index": i},
        "lcdm_planck": {**base, "jacobian_richardson": jr.tolist(),
                        "jacobian_by_step": {str(s): jac[s].tolist() for s in STEPS},
                        "target_sigma_full_cov": target_sigma,
                        "target_sigma_by_step": sigma_by_step,
                        "vector_covariance": (jr @ cov @ jr.T).tolist(),
                        "jacobian_w0_wa_fixed_cmb": jw.tolist(), "w_step": dw},
        "cpl_c4": cpl,
        "lcdm_c4": lcdm_c4,
    }
    (ROOT / "prediction_camb.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")
    print("LCDM target", mu[i], "sigma", target_sigma, sigma_by_step, "H0", base["H0"], "rd", base["rdrag"])
    for sn, v in cpl.items():
        print("CPL", sn, v["vector"][i], v["H0"], v["rdrag"], "| LCDM C4", lcdm_c4[sn]["vector"][i])


if __name__ == "__main__":
    main()
