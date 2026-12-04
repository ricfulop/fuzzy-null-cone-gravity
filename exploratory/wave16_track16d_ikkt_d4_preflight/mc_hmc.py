"""Positive-weight hybrid Monte Carlo for the type-I D = 4 model (task P4; SU(2) validation run).

Weight  Pf M(X) e^{-S_b(X)}  with  Pf = sqrt det(H^dag H + 4 Omega^2) > 0  (P1), so no reweighting and
no phase.  Many independent chains are advanced together (vectorised over the chain index) with a
leapfrog integrator, randomised trajectory length and a Metropolis test.  Diagnostics per observable:
split R-hat (Gelman-Rubin on half-chains), integrated autocorrelation time with Sokal's automatic
window (c = 6) on the chain-averaged autocovariance, and ESS = total samples / (2 tau_int).
"""
from __future__ import annotations

import json
import math
import sys
import time

import numpy as np

from d4_model import D4Model


class BatchedAction:
    def __init__(self, model: D4Model):
        self.m = model
        self.F = model.F
        self.f = model.f
        self.dH = model.dH_flat                    # (4F, 2F, 2F)
        self.c = 4.0 * model.omega ** 2
        self.om2 = model.omega ** 2

    def parts(self, x):
        """x: (B, 4, F).  Returns S_b, log Pf, gradient of S = S_b - log Pf, plus observables."""
        B = x.shape[0]
        F = self.F
        Fij = np.einsum("abc,nia,njb->nijc", self.f, x, x, optimize=True)
        S4 = 0.25 * np.einsum("nijc,nijc->n", Fij, Fij)
        R2 = np.einsum("nia,nia->n", x, x)
        gS4 = np.einsum("nkjc,abc,njb->nka", Fij, self.f, x, optimize=True)
        xf = x.reshape(B, 4 * F)
        H = np.einsum("ni,iab->nab", xf, self.dH, optimize=True)
        Hd = np.conj(np.transpose(H, (0, 2, 1)))
        A = Hd @ H + self.c * np.eye(2 * F)[None]
        L = np.linalg.cholesky(A)
        logpf = np.sum(np.log(np.real(np.einsum("nii->ni", L))), axis=1)    # 1/2 log det A
        K = np.linalg.inv(A)
        KHd = K @ Hd
        glogpf = np.real(np.einsum("nab,iba->ni", KHd, self.dH, optimize=True)).reshape(B, 4, F)
        trK = np.real(np.einsum("nii->n", K))
        Sb = S4 + self.om2 * R2
        grad = gS4 + 2.0 * self.om2 * x - glogpf
        return Sb - logpf, grad, {"S4": S4, "R2": R2, "trK": trK,
                                  "TrX1sq_over_N": np.einsum("na,na->n", x[:, 0], x[:, 0]) / self.m.N,
                                  "TrXsq_sym_over_N": R2 / (4.0 * self.m.N)}


def hmc(N, omega, n_chains, n_therm, n_traj, eps, n_lf, seed, record_every=1, log=None):
    rng = np.random.default_rng(seed)
    model = D4Model(N, omega)
    act = BatchedAction(model)
    F = model.F
    x = rng.normal(0.0, 1.0 / (math.sqrt(2.0) * omega), size=(n_chains, 4, F))
    S, g, obs = act.parts(x)
    names = ["TrX1sq_over_N", "TrXsq_sym_over_N", "S4", "R2", "trK"]
    traces = {k: [] for k in names}
    acc_total = 0.0
    n_total = 0
    t0 = time.process_time()
    dH_hist = []
    for it in range(n_therm + n_traj):
        p = rng.normal(size=x.shape)
        H0 = S + 0.5 * np.einsum("nia,nia->n", p, p)
        nl = int(rng.integers(max(1, n_lf // 2), n_lf + 1))
        xn = x.copy()
        pn = p - 0.5 * eps * g
        for k in range(nl):
            xn = xn + eps * pn
            Sn, gn, obsn = act.parts(xn)
            if k < nl - 1:
                pn = pn - eps * gn
        pn = pn - 0.5 * eps * gn
        H1 = Sn + 0.5 * np.einsum("nia,nia->n", pn, pn)
        dH = H1 - H0
        accept = np.log(rng.uniform(size=n_chains)) < -dH
        x[accept] = xn[accept]
        S[accept] = Sn[accept]
        g[accept] = gn[accept]
        for k in obs:
            obs[k][accept] = obsn[k][accept]
        if it >= n_therm:
            acc_total += accept.mean()
            n_total += 1
            dH_hist.append(float(np.mean(np.exp(-np.clip(dH, -50, 50)))))
            if (it - n_therm) % record_every == 0:
                for k in names:
                    traces[k].append(obs[k].copy())
        if log is not None and (it + 1) % 500 == 0:
            print(f"[hmc N={N}] traj {it + 1}/{n_therm + n_traj} acc={accept.mean():.3f} "
                  f"<O>={np.mean(obs['TrX1sq_over_N']):.5f} cpu={time.process_time() - t0:.0f}s",
                  file=log, flush=True)
    cpu = time.process_time() - t0
    out = {"N": N, "omega": omega, "n_chains": n_chains, "n_therm": n_therm, "n_traj": n_traj,
           "eps": eps, "n_leapfrog_max": n_lf, "seed": seed, "acceptance": acc_total / max(n_total, 1),
           "creutz_exp_minus_dH": float(np.mean(dH_hist)) if dH_hist else None, "cpu_seconds": cpu}
    stats = {}
    for k in names:
        arr = np.array(traces[k]).T          # (chains, samples)
        stats[k] = chain_stats(arr)
    out["observables"] = stats
    return out


def autocorr_time(arr):
    """Integrated autocorrelation time of the chain-averaged normalised autocovariance (Sokal window c=6)."""
    n_ch, n = arr.shape
    y = arr - arr.mean(axis=1, keepdims=True)
    nfft = 1 << int(math.ceil(math.log2(2 * n)))
    fy = np.fft.rfft(y, n=nfft, axis=1)
    acov = np.fft.irfft(fy * np.conj(fy), n=nfft, axis=1)[:, :n].real
    acov = acov.mean(axis=0) / np.arange(n, 0, -1)
    rho = acov / acov[0]
    tau = 0.5
    for W in range(1, n):
        tau += rho[W]
        if W >= 6.0 * tau:
            break
    return float(tau), int(W)


def chain_stats(arr):
    n_ch, n = arr.shape
    mean = float(arr.mean())
    tau, W = autocorr_time(arr)
    ntot = n_ch * n
    ess = ntot / (2.0 * tau)
    var = float(arr.var(ddof=1))
    se = math.sqrt(var / ess)
    # split R-hat
    half = n // 2
    parts = np.concatenate([arr[:, :half], arr[:, half:2 * half]], axis=0)
    m, nn = parts.shape
    cm = parts.mean(axis=1)
    Bv = nn * cm.var(ddof=1)
    Wv = parts.var(axis=1, ddof=1).mean()
    vhat = (nn - 1) / nn * Wv + Bv / nn
    rhat = math.sqrt(vhat / Wv)
    # batch-means cross-check of the error (chains as independent batches)
    se_chains = float(arr.mean(axis=1).std(ddof=1) / math.sqrt(n_ch))
    return {"mean": mean, "std_error": se, "std_error_chain_batches": se_chains, "tau_int": tau,
            "sokal_window": W, "ess": ess, "n_samples": ntot, "split_rhat": rhat, "variance": var}


if __name__ == "__main__":
    N = int(sys.argv[1])
    n_chains = int(sys.argv[2])
    n_traj = int(sys.argv[3])
    eps = float(sys.argv[4])
    nlf = int(sys.argv[5])
    seed = int(sys.argv[6]) if len(sys.argv) > 6 else 1600 + N
    out = hmc(N, 1.0, n_chains, max(200, n_traj // 10), n_traj, eps, nlf, seed, log=sys.stderr)
    print(json.dumps(out, indent=1, allow_nan=False))
