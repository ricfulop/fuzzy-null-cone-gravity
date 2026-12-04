"""Audit X19F: freeze-ready PROPOSAL for a better-powered blind DR3 BAO addendum (does not alter 19F's freeze).

Builds addendum_proposal.json from DR2 inputs, this audit's CAMB path (prediction_camb.json) and the power
study (power_audit.json), and provides the reference evaluator `evaluate(y3, c3, spec)`.

The evaluator is exercised here ONLY on synthetic draws (self-check). It must never be run on DESI DR3 or
later BAO measurements before the proposal has been adopted and frozen with an external timestamp.
"""
import hashlib
import json
import sys
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.stats import norm

ROOT = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT))
import bao_core as bc  # noqa: E402
import power as pw  # noqa: E402

RHO_BAND = (0.60, 0.85)
N_RHO = 26
SYS_FRAC = 1.0e-3
FAMILYWISE_ALPHA = pw.ALPHA_FW
SLOT_Z = pw.zcrit(2, False)


def _sym_pow(m, p):
    vals, vecs = np.linalg.eigh(0.5 * (m + m.T))
    return (vecs * vals**p) @ vecs.T


def geometric_mean(a, b):
    """Matrix geometric mean A # B = A^1/2 (A^-1/2 B A^-1/2)^1/2 A^1/2 (equals A/sqrt(r) when B = A/r)."""
    ah, aih = _sym_pow(a, 0.5), _sym_pow(a, -0.5)
    return ah @ _sym_pow(aih @ b @ aih, 0.5) @ ah


def _sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def sys_cov(m, frac=SYS_FRAC):
    return frac**2 * (np.diag(m**2) + np.outer(m, m))


def build_spec():
    z, y2, kind, c2 = bc.load_dr2()
    camb = json.loads((ROOT / "prediction_camb.json").read_text())
    power = json.loads((ROOT / "power_audit.json").read_text())["addendum"]
    lc = camb["lcdm_planck"]
    alt = {sn: camb["cpl_c4"][sn]["vector"] for sn in ("Union3", "DES-SN5YR", "Pantheon+")}

    def pick(key):
        p = power[key]
        return {"power_mc": p["power_mc"], "mc_se": p["mc_se_power"], "size_mc": p["size_mc"],
                "D_central": p["D_central"], "D_band": [p["D_min_over_band"], p["D_max_over_band"]],
                "analytic_power_central_no_envelope": p["analytic_power_central_no_envelope"]}

    return {
        "schema": "x19f_audit_addendum_proposal_v1",
        "status": ("PROPOSAL ONLY. Not part of Track 19F's freeze 32bc5ed9e914aef5ce9a6117e986ad224ed83d60 and does "
                   "not modify it. Becomes binding only if the orchestrator adopts it and it is committed with an "
                   "external timestamp before any DESI DR3 BAO release is public."),
        "name": "DR2-conditional multi-bin directional increment test, 2 one-sided slots",
        "why": ("19F's frozen single-bin rule has power 2.9e-4 (route A) and 8.9e-7 (route B) against Union3. "
                "This design uses all 13 DR2-layout entries, conditions on the observed DR2 vector in the same "
                "nested-estimator model, uses one route and 2 one-sided slots at the same familywise alpha, and "
                "models same-kernel systematics as covariance instead of interval padding."),
        "familywise_alpha": FAMILYWISE_ALPHA,
        "slots": ["reject LCDM toward Union3", "reject Union3 toward LCDM"],
        "slot_z_one_sided": SLOT_Z,
        "hypotheses": {
            "LCDM": ("Planck 2018 TT,TE,EE+lowE+lensing LCDM: latent 13-vector mean mu_L and covariance "
                     "Sigma_P = J C_P J^T (Richardson CAMB Jacobian, chain covmat block for ombh2, omch2, theta)."),
            "Union3": "Track 17F C4 Union3 CPL best fit (A_L free), zero theory covariance.",
            "reported_only_not_tested": ["DES-SN5YR", "Pantheon+"],
        },
        "data_layout": {"z_eff": z.tolist(), "kind": kind,
                        "dr2_mean_sha256": _sha(ROOT / "inputs/desi_dr2_bao_mean.txt"),
                        "dr2_cov_sha256": _sha(ROOT / "inputs/desi_dr2_bao_cov.txt"),
                        "camb_vectors_from": "prediction_camb.json (camb 2.0.5, PPF, mnu 0.06, nnu 3.044)"},
        "frozen_vectors": {"y2_DR2": y2.tolist(), "C2_DR2": c2.tolist(), "mu_L": lc["vector"],
                           "Sigma_P": lc["vector_covariance"], "mu_Union3": alt["Union3"],
                           "mu_DES-SN5YR": alt["DES-SN5YR"], "mu_Pantheon+": alt["Pantheon+"]},
        "rule": {
            "hold_conditions": [
                "DR3 publishes no Gaussian BAO likelihood (mean vector and covariance) with the same 13 tracer/kind entries",
                "any |z_eff(DR3) - z_eff(DR2)| > 0.02 for a matched entry",
                "C2 - C3 is not positive definite (DR3 not strictly more informative than DR2 on every direction)",
                "DR3 likelihood changes the r_d convention, fiducial-cosmology treatment or blinding status relative to DR2",
            ],
            "geometric_mean": "G = C2^1/2 (C2^-1/2 C3 C2^-1/2)^1/2 C2^1/2 ; r_hat = (det C2 / det C3)^(1/13) (reported)",
            "cross_covariance": "K(rho) = rho G for rho on linspace(0.60, 0.85, 26); joint [[C2,K],[K,C3]] is PSD for all rho < 1",
            "conditional_LCDM": ("m_L = mu_L + (Sigma_P + K)(Sigma_P + C2)^-1 (y2 - mu_L); "
                                 "S_L = Sigma_P + C3 - (Sigma_P + K)(Sigma_P + C2)^-1 (Sigma_P + K) + S_sys(mu_L)"),
            "conditional_Union3": "m_U = mu_U + K C2^-1 (y2 - mu_U); S_U = C3 - K C2^-1 K + S_sys(mu_U)",
            "systematics": "S_sys(m) = (0.001)^2 [diag(m^2) + m m^T] (per-entry plus coherent scale, each 0.1%)",
            "statistic": ("T_L(rho) = d^T S_L^-1 (y3 - m_L) / sqrt(d^T S_L^-1 d), d = m_U - m_L ; "
                          "T_U(rho) = e^T S_U^-1 (y3 - m_U) / sqrt(e^T S_U^-1 e), e = m_L - m_U"),
            "decision": "reject LCDM iff min_rho T_L > 3.000 ; reject Union3 iff min_rho T_U > 3.000",
            "labels": ["LCDM_REJECTED", "UNION3_REJECTED", "BOTH_REJECTED", "NEITHER_REJECTED", "HOLD"],
            "secondary_non_decisional": [
                "Gaussian log-likelihood ratio ln L_U - ln L_L at rho_hat = 1/sqrt(r_hat)",
                "2-dof (w0, wa) chi^2 on the conditional residual (reported, not a slot)",
            ],
            "reporting_rule": ("NEITHER_REJECTED is the expected outcome under either hypothesis and is not evidence "
                               "for either; report it with the pre-registered power below."),
        },
        "pre_registered_power": {
            "assumed_volume_ratio_V3_over_V2": 5.0 / 3.0,
            "assumed_rho_true": 1.0 / sqrt(5.0 / 3.0),
            "reject_LCDM_given_Union3": pick("primary_multibin_reject_LCDM"),
            "reject_Union3_given_LCDM": pick("primary_multibin_reject_Union3"),
            "no_systematics": pick("primary_multibin_no_sys"),
            "worst_case_aligned_bias_bound_0p1pct": pick("primary_multibin_worst_case_bias_bound"),
            "no_rho_envelope": pick("primary_multibin_no_envelope"),
            "rho_true_0.60": pick("rho_true_low_0.60"),
            "rho_true_0.85": pick("rho_true_high_0.85"),
            "volume_ratio_1.40": {"power_mc": power["volume_band"]["1.40"]["power_mc"],
                                  "D_central": power["volume_band"]["1.40"]["D_central"]},
            "volume_ratio_2.00": {"power_mc": power["volume_band"]["2.00"]["power_mc"],
                                  "D_central": power["volume_band"]["2.00"]["D_central"]},
            "alt_DES-SN5YR_D": power["alt_DES-SN5YR"]["D_central"],
            "alt_Pantheon+_D": power["alt_Pantheon+"]["D_central"],
            "two_dof_w0wa": power["two_dof_w0wa_family"],
            "increment_volume_for_D_3_in_DR2_units_sqrt_scaling": power["increment_volume_for_D_equal_3_in_DR2_units"],
            "increment_volume_for_D_3_in_DR2_units_exact_no_sys": power["increment_volume_for_D_equal_3_exact_no_sys"],
            "increment_volume_for_D_3_in_DR2_units_with_sys": power["increment_volume_for_D_equal_3_with_sys"],
        },
        "frozen_19F_rule_power_for_comparison": {
            "route_A_reject_LCDM_given_Union3": 2.868e-4, "route_B_reject_LCDM_given_Union3": 8.93e-7},
    }


def evaluate(y3, c3, spec, rho_grid=None):
    """Reference evaluator of the proposed rule (decision only; never call on real DR3 data before freeze)."""
    f = spec["frozen_vectors"]
    y2, c2 = np.array(f["y2_DR2"]), np.array(f["C2_DR2"])
    mu_l, sp, mu_u = np.array(f["mu_L"]), np.array(f["Sigma_P"]), np.array(f["mu_Union3"])
    ev = np.linalg.eigvalsh(_sym_pow(c3, -0.5) @ c2 @ _sym_pow(c3, -0.5))
    if ev.min() <= 1.0:
        return {"label": "HOLD", "reason": "C2 - C3 not positive definite"}
    g = geometric_mean(c2, c3)
    grid = np.linspace(*RHO_BAND, N_RHO) if rho_grid is None else np.asarray(rho_grid)
    tl, tu = [], []
    for rho in grid:
        k = rho * g
        a = sp + k
        inv = np.linalg.inv(sp + c2)
        m_l = mu_l + a @ inv @ (y2 - mu_l)
        s_l = sp + c3 - a @ inv @ a.T + sys_cov(mu_l)
        kc = k @ np.linalg.inv(c2)
        m_u = mu_u + kc @ (y2 - mu_u)
        s_u = c3 - kc @ k + sys_cov(mu_u)
        d = m_u - m_l
        wl = np.linalg.solve(s_l, d)
        tl.append(float(wl @ (y3 - m_l)) / sqrt(float(d @ wl)))
        wu = np.linalg.solve(s_u, -d)
        tu.append(float(wu @ (y3 - m_u)) / sqrt(float(d @ -wu)))
    rej_l, rej_u = min(tl) > SLOT_Z, min(tu) > SLOT_Z
    label = {(True, True): "BOTH_REJECTED", (True, False): "LCDM_REJECTED",
             (False, True): "UNION3_REJECTED", (False, False): "NEITHER_REJECTED"}[(rej_l, rej_u)]
    return {"label": label, "min_T_LCDM": min(tl), "min_T_Union3": min(tu),
            "r_hat": float(np.exp(np.mean(np.log(ev))))}


def self_check(spec, n=4000, seed=20261203):
    """Synthetic-only check: evaluator matches power.py's conditional model, and its size/power rates are
    consistent with the pre-registered Monte Carlo (no DR3 data involved)."""
    inp = pw.load_inputs()
    r = 5.0 / 3.0
    c3 = inp["c2"] / r
    g = geometric_mean(inp["c2"], c3)
    geo_err = float(np.max(np.abs(g - inp["c2"] / sqrt(r))))
    rng = np.random.default_rng(seed)
    rates = {}
    for truth in ("LCDM", "Union3"):
        m, s = pw.conditional(inp, truth, 1 / sqrt(r), r)
        s = s + sys_cov(m)
        draws = rng.multivariate_normal(m, s, size=n, method="cholesky")
        labels = [evaluate(y, c3, spec, rho_grid=np.linspace(*RHO_BAND, 6))["label"] for y in draws]
        rates[truth] = {lab: labels.count(lab) / n for lab in sorted(set(labels))}
    shifted = pw.conditional(inp, "Union3", 1 / sqrt(r), r)[0] + 4.0 * (
        pw.conditional(inp, "Union3", 1 / sqrt(r), r)[0] - pw.conditional(inp, "LCDM", 1 / sqrt(r), r)[0])
    far = evaluate(shifted, c3, spec)["label"]
    hold = evaluate(np.zeros(13), inp["c2"] * 1.01, spec)["label"]
    return {"geometric_mean_max_abs_err_vs_C2_over_sqrt_r": geo_err, "synthetic_rates_n": n,
            "synthetic_label_rates": rates, "far_alternative_label": far, "worse_than_DR2_label": hold,
            "note": "Synthetic draws only; no DESI DR3 data used."}


def main():
    spec = build_spec()
    spec["self_check_synthetic"] = self_check(spec)
    (ROOT / "addendum_proposal.json").write_text(json.dumps(spec, indent=1, allow_nan=False) + "\n")
    print(json.dumps(spec["self_check_synthetic"], indent=1))
    print("slot z", SLOT_Z, "alpha", FAMILYWISE_ALPHA, "size per slot", float(norm.sf(SLOT_Z)))


if __name__ == "__main__":
    main()
