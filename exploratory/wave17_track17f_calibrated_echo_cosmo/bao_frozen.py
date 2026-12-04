"""Frozen LCDM prediction for the DESI BAO entry at z_eff = 0.934 (dossier v2 entry iii).

Parameters: Planck 2018 VI (arXiv:1807.06209v4), Table 2, column "TT,TE,EE+lowE+lensing", 68% means:
  omega_b h^2 = 0.02237 +- 0.00015, omega_c h^2 = 0.1200 +- 0.0012, 100 theta_MC = 1.04092 +- 0.00031,
  tau = 0.0544 +- 0.0073, ln(1e10 A_s) = 3.044 +- 0.014, n_s = 0.9649 +- 0.0042; one massive neutrino 0.06 eV.
No likelihood is evaluated. The prediction uncertainty propagates the quoted 1-sigma of (omega_b, omega_c,
100 theta_MC) one at a time with CAMB and adds them in quadrature (correlations ignored: conservative
for the dominant omega_c direction). D_M/r_d and D_H/r_d depend on the late-time expansion only, so tau,
A_s and n_s do not enter.
"""
import camb
import numpy as np

from common import pinned, save

C_KMS = 299792.458
Z = 0.934
CENTRAL = {"ombh2": 0.02237, "omch2": 0.1200, "theta100": 1.04092}
SIGMA = {"ombh2": 0.00015, "omch2": 0.0012, "theta100": 0.00031}


def desi_dr2():
    rows = [ln.split() for ln in pinned("desi_dr2_mean").read_text().splitlines() if ln and not ln.startswith("#")]
    cov = np.loadtxt(pinned("desi_dr2_cov"))
    i = [k for k, r in enumerate(rows) if abs(float(r[0]) - Z) < 1e-9 and r[2] == "DM_over_rs"][0]
    return {"DM_over_rd": float(rows[i][1]), "DM_over_rd_sigma": float(np.sqrt(cov[i, i])),
            "source": "DESI DR2 BAO mean and covariance (CobayaSampler bao_data desi_bao_dr2, hash-pinned)"}


SIGMA_DR3_FORECAST = 0.1253  # X16F-verified 3/5-year exposure scaling of the DR2 error (16F dossier v1)


def predict(p):
    pars = camb.CAMBparams()
    pars.set_dark_energy(w=-1.0, wa=0.0, dark_energy_model="ppf")
    pars.set_cosmology(cosmomc_theta=p["theta100"] / 100.0, ombh2=p["ombh2"], omch2=p["omch2"], mnu=0.06, nnu=3.044,
                       tau=0.0544, theta_H0_range=[30, 120])
    pars.InitPower.set_params(As=np.exp(3.044) * 1e-10, ns=0.9649)
    res = camb.get_background(pars)
    rd = res.get_derived_params()["rdrag"]
    dm = float(res.comoving_radial_distance(Z))
    dh = C_KMS / float(res.hubble_parameter(Z))
    return {"DM_over_rd": dm / rd, "DH_over_rd": dh / rd, "rd_Mpc": rd, "H0": pars.H0, "omegam": res.get_Omega("cdm") + res.get_Omega("baryon") + res.get_Omega("nu")}


def main():
    DESI_DR2 = desi_dr2()
    c = predict(CENTRAL)
    contrib = {}
    for k, s in SIGMA.items():
        up = predict({**CENTRAL, k: CENTRAL[k] + s})
        dn = predict({**CENTRAL, k: CENTRAL[k] - s})
        contrib[k] = {"DM_over_rd": 0.5 * abs(up["DM_over_rd"] - dn["DM_over_rd"]),
                      "DH_over_rd": 0.5 * abs(up["DH_over_rd"] - dn["DH_over_rd"])}
    sig_dm = float(np.sqrt(sum(v["DM_over_rd"] ** 2 for v in contrib.values())))
    sig_dh = float(np.sqrt(sum(v["DH_over_rd"] ** 2 for v in contrib.values())))
    resid_dr2 = (DESI_DR2["DM_over_rd"] - c["DM_over_rd"]) / np.sqrt(DESI_DR2["DM_over_rd_sigma"] ** 2 + sig_dm ** 2)
    out = {"z_eff": Z, "parameters": CENTRAL, "parameter_sigma": SIGMA, "camb_version": camb.__version__,
           "prediction": c, "sigma_pred": {"DM_over_rd": sig_dm, "DH_over_rd": sig_dh}, "sigma_contributions": contrib,
           "desi_dr2": DESI_DR2, "dr2_residual_sigma_DM": float(resid_dr2),
           "dr3_forecast_sigma_DM": SIGMA_DR3_FORECAST,
           "dr3_threshold_abs_DM": float(3.0 * np.sqrt(SIGMA_DR3_FORECAST ** 2 + sig_dm ** 2))}
    save("bao_frozen_prediction.json", out)
    print(out)


if __name__ == "__main__":
    main()
