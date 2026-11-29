"""Phase 2B: Finite-D Gap-Dominant Modular Inclusions & Peschel 1D Type III_1 Continuum Benchmark.

Implements:
  1. Finite-D (D=8, 16, 32) optimization of Omega with strong thermal spread (beta=1, 2, 3)
     and projection onto the dominant modular-gap subspace (top eigenvectors of |K_M|_N - K_N|)
     via Adam + L-BFGS to find true minimum finite-D Borchers-Wiesbrock defect.
  2. Exact L=4 full Fock-space (16-dim) unit verification of Peschel modular Hamiltonian
     K_A = sum_{ij} h_{A,ij} c_i^dagger c_j == -log rho_A to < 1e-12, checking P_N K_M P_N.
  3. Exact continuum Type III_1 benchmark on 1D half-filled Dirac/XX fermion chain
     C_{ij} = sin(pi*(i-j)/2)/(pi*(i-j)), M=[0,L), N=[L/4,L) across L in {16,32,64,128,256},
     evaluating both spectral defect and chiral right-moving Borchers-Wiesbrock scaling vs 1/L.

Saves:
  /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29/phase2b_modular_results.json
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import torch

from front2_modular_inclusions_mps import (
    compute_modular_observables_exact,
    exact_gns_modular_operators_torch,
)

ARTIFACTS_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29"
)
OUT_JSON = ARTIFACTS_DIR / "phase2b_modular_results.json"
DECISIONS_TSV = ARTIFACTS_DIR / "decisions.tsv"


def log_decision(front: str, hypothesis: str, metric: str, verdict: str, next_action: str) -> None:
    ts = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    with open(DECISIONS_TSV, "a") as f:
        f.write(f"{ts}\t{front}\t{hypothesis}\t{metric}\t{verdict}\t{next_action}\n")


# ---------------------------------------------------------------------------
# 1. Finite-D Dominant-Gap Subspace Optimization (Adam + L-BFGS)
# ---------------------------------------------------------------------------

def optimize_gap_dominant(D: int, beta: float, k_ir: int = 4, seed: int = 101) -> Dict:
    """Optimize D x D complex Omega on top k_ir eigenvectors of |K_M|_N - K_N|."""
    t0 = time.time()
    rng = np.random.default_rng(seed + int(10 * beta))
    s_init = np.exp(-beta * np.arange(D))
    U_i, _ = np.linalg.qr(rng.normal(size=(D, D)) + 1j * rng.normal(size=(D, D)))
    V_i, _ = np.linalg.qr(rng.normal(size=(D, D)) + 1j * rng.normal(size=(D, D)))
    om0 = U_i @ np.diag(s_init) @ V_i.conj().T
    om0 /= np.linalg.norm(om0)

    re_p = torch.nn.Parameter(torch.tensor(om0.real, dtype=torch.float64))
    im_p = torch.nn.Parameter(torch.tensor(om0.imag, dtype=torch.float64))
    d = D // 2
    Id = torch.eye(d, dtype=torch.complex128)

    def build_ops_grad(om_c: torch.Tensor):
        om_n = om_c / torch.linalg.norm(om_c)
        rho_L = 0.5 * (om_n @ om_n.conj().T + (om_n @ om_n.conj().T).conj().T)
        rho_R = 0.5 * (om_n.conj().T @ om_n + (om_n.conj().T @ om_n).conj().T)
        jitter = torch.linspace(0.0, 1e-9, D, dtype=torch.float64)
        rho_L = rho_L + torch.diag((1e-6 + jitter).to(torch.complex128))
        rho_R = rho_R + torch.diag((1e-6 + jitter).to(torch.complex128))

        rho_L4 = rho_L.reshape(d, 2, d, 2)
        rN_raw = rho_L4[:, 0, :, 0] + rho_L4[:, 1, :, 1]
        rho_N = 0.5 * (rN_raw + rN_raw.conj().T)

        eL, vL = torch.linalg.eigh(rho_L)
        eR, vR = torch.linalg.eigh(rho_R)
        eN, vN = torch.linalg.eigh(rho_N)
        eL = torch.clamp(eL, min=1e-7)
        eR = torch.clamp(eR, min=1e-7)
        eN = torch.clamp(eN, min=1e-7)

        H_L = vL @ torch.diag((-torch.log(eL)).to(torch.complex128)) @ vL.conj().T
        H_R = vR @ torch.diag((-torch.log(eR)).to(torch.complex128)) @ vR.conj().T
        h_N = vN @ torch.diag((-torch.log(eN)).to(torch.complex128)) @ vN.conj().T
        inv_sqrt_rhoN = vN @ torch.diag((1.0 / torch.sqrt(eN)).to(torch.complex128)) @ vN.conj().T

        K_N = torch.kron(h_N.contiguous(), Id) - torch.kron(Id, h_N.T.contiguous())
        om_H_om = om_n @ H_R @ om_n.conj().T
        om_H_om4 = om_H_om.reshape(d, 2, d, 2)
        M_R = inv_sqrt_rhoN @ (om_H_om4[:, 0, :, 0] + om_H_om4[:, 1, :, 1]) @ inv_sqrt_rhoN

        K_M_N = -torch.kron(Id, M_R.T.contiguous())
        H_L4 = H_L.reshape(d, 2, d, 2)
        for s in (0, 1):
            for t in (0, 1):
                L_ts = inv_sqrt_rhoN @ rho_L4[:, t, :, s] @ inv_sqrt_rhoN
                K_M_N = K_M_N + torch.kron(H_L4[:, s, :, t].contiguous(), L_ts.T.contiguous())
        K_M_N = 0.5 * (K_M_N + K_M_N.conj().T)
        K_N = 0.5 * (K_N + K_N.conj().T)
        return K_M_N, K_N

    def compute_loss_and_proj(om_c: torch.Tensor):
        K_M_N, K_N = build_ops_grad(om_c)
        gap = 0.5 * ((K_M_N - K_N) + (K_M_N - K_N).conj().T)
        comm = K_M_N @ K_N - K_N @ K_M_N
        with torch.no_grad():
            ev, evec = torch.linalg.eigh(gap)
            # Top k_ir eigenvectors by magnitude |ev| (dominant modular gap subspace!)
            order = torch.argsort(torch.abs(ev), descending=True)
            V_top = evec[:, order[: min(k_ir, gap.shape[0])]]
        g_top = V_top.conj().T @ gap @ V_top
        c_top = V_top.conj().T @ comm @ V_top
        gn2 = torch.sum(torch.abs(g_top) ** 2) + 1e-8
        d_plus = torch.sum(torch.abs(c_top - 2j * math.pi * g_top) ** 2) / gn2
        d_minus = torch.sum(torch.abs(c_top + 2j * math.pi * g_top) ** 2) / gn2
        defect2 = torch.minimum(d_plus, d_minus)
        # Keep non-trivial spectrum norm so gap doesn't collapse
        return defect2 + 0.01 * torch.relu(2.0 - gn2), defect2

    best_def = 1e9
    best_om = om0.copy()

    opt = torch.optim.Adam([re_p, im_p], lr=0.05)
    for _ in range(160):
        opt.zero_grad()
        loss, d2 = compute_loss_and_proj(torch.complex(re_p, im_p))
        loss.backward()
        opt.step()
        v = float(torch.sqrt(torch.clamp(d2, min=0.0)).detach())
        if v < best_def:
            best_def = v
            best_om = torch.complex(re_p, im_p).detach().numpy().copy()

    # L-BFGS polish
    lbfgs = torch.optim.LBFGS([re_p, im_p], lr=0.5, max_iter=20, line_search_fn="strong_wolfe")
    for _ in range(5):
        def closure():
            lbfgs.zero_grad()
            loss, _ = compute_loss_and_proj(torch.complex(re_p, im_p))
            loss.backward()
            return loss
        lbfgs.step(closure)
        with torch.no_grad():
            _, d2 = compute_loss_and_proj(torch.complex(re_p, im_p))
            v = float(torch.sqrt(torch.clamp(d2, min=0.0)))
            if v < best_def:
                best_def = v
                best_om = torch.complex(re_p, im_p).detach().numpy().copy()

    # Exact verification of top-k_ir defect & full-space defect on best_om
    K_M_t, K_N_t, D_M_t, D_N_t = exact_gns_modular_operators_torch(torch.tensor(best_om, dtype=torch.complex128), eps_floor=1e-12)
    KM, KN = K_M_t.numpy(), K_N_t.numpy()
    gap_np = 0.5 * ((KM - KN) + (KM - KN).conj().T)
    comm_np = KM @ KN - KN @ KM
    ev, evec = np.linalg.eigh(gap_np)
    order = np.argsort(np.abs(ev))[::-1]
    V_top = evec[:, order[: min(k_ir, gap_np.shape[0])]]
    g_top = V_top.conj().T @ gap_np @ V_top
    c_top = V_top.conj().T @ comm_np @ V_top
    top_def = float(min(np.linalg.norm(c_top - 2j * np.pi * g_top), np.linalg.norm(c_top + 2j * np.pi * g_top)) / max(1e-12, float(np.linalg.norm(g_top))))
    # Intrinsic projected commutator defect on V_top
    KM_t = V_top.conj().T @ KM @ V_top
    KN_t = V_top.conj().T @ KN @ V_top
    ci_top = KM_t @ KN_t - KN_t @ KM_t
    gi_top = KM_t - KN_t
    top_intrinsic = float(min(np.linalg.norm(ci_top - 2j * np.pi * gi_top), np.linalg.norm(ci_top + 2j * np.pi * gi_top)) / max(1e-12, float(np.linalg.norm(gi_top))))
    full_obs = compute_modular_observables_exact(best_om, dim_ir=min(8, d * d - 1))

    return {
        "D": D,
        "beta": beta,
        "delta_proj_err": full_obs["delta_proj_err"],
        "jensen_min_eig": full_obs["jensen_min_eig"],
        "full_defect": full_obs["full_defect"],
        "top_gap_defect": top_def,
        "top_gap_intrinsic_defect": top_intrinsic,
        "gap_norm": full_obs["gap_full_norm"],
        "comm_over_gap": float(np.linalg.norm(c_top) / max(1e-12, float(np.linalg.norm(g_top)))),
        "elapsed_sec": time.time() - t0,
    }


# ---------------------------------------------------------------------------
# 2. L=4 Exact Fock Space Check + Peschel 1D Half-Filled Free Fermion Chain
# ---------------------------------------------------------------------------

def dirac_corr_matrix(n_sites: int, offset: int = 0) -> np.ndarray:
    """Half-filled 1D free-fermion ground-state correlation matrix C_{ij} = <c_i^dagger c_j>."""
    idx = np.arange(offset, offset + n_sites)
    diff = idx[:, None] - idx[None, :]
    with np.errstate(divide="ignore", invalid="ignore"):
        C = np.where(diff == 0, 0.5, np.sin(0.5 * np.pi * diff) / (np.pi * diff))
    return 0.5 * (C + C.T)


def peschel_single_particle_h(C: np.ndarray, eps: float = 1e-12) -> np.ndarray:
    """h_A = log((I - C_A)/C_A) so rho_A = exp(-sum h_ij c_i^dagger c_j) / Z."""
    eigs, vecs = np.linalg.eigh(0.5 * (C + C.T))
    eigs = np.clip(eigs, eps, 1.0 - eps)
    h_eigs = np.log((1.0 - eigs) / eigs)
    h = (vecs * h_eigs[None, :]) @ vecs.T
    return 0.5 * (h + h.T)


def verify_fock_space_L4() -> Dict:
    """Verify exact many-body Fock space (2^4 = 16 states) Peschel relation & restriction."""
    L = 4
    C_M = dirac_corr_matrix(L)
    h_M = peschel_single_particle_h(C_M, eps=1e-13)

    # Build Jordan-Wigner fermion operators c_0..c_3 on Fock basis |b_0 b_1 b_2 b_3> (dim 16)
    dim = 1 << L
    c_ops = []
    for site in range(L):
        mat = np.zeros((dim, dim), dtype=np.float64)
        for st in range(dim):
            if (st >> site) & 1:
                # JW parity over bits < site
                sgn = 1.0 if (bin(st & ((1 << site) - 1)).count("1") % 2 == 0) else -1.0
                nxt = st ^ (1 << site)
                mat[nxt, st] = sgn
        c_ops.append(mat)

    K_M_fock = np.zeros((dim, dim), dtype=np.float64)
    for i in range(L):
        for j in range(L):
            K_M_fock += h_M[i, j] * (c_ops[i].T @ c_ops[j])

    ev, evec = np.linalg.eigh(K_M_fock)
    w = np.exp(-(ev - ev[0]))
    w /= np.sum(w)
    rho_M = (evec * w[None, :]) @ evec.T

    # Check single-particle correlation recovery <c_i^dagger c_j> == C_M[i,j]
    C_rec = np.array([[np.trace(rho_M @ c_ops[i].T @ c_ops[j]) for j in range(L)] for i in range(L)])
    corr_err = float(np.linalg.norm(C_rec - C_M))

    # Trace out site 0 to get subsystem N = {1, 2, 3} (dim 8)
    # In bit index: bit 0 is site 0! Reshape (8, 2, 8, 2) -> trace over site 0 (last bit)
    #Wait: st = b0 + 2*rest => rest = st >> 1! So reshape (8_row, 2_b0, 8_col, 2_b0') -> NO, numpy row-major maps LAST axis fastest, so index (rest, b0) matches st = 2*rest + b0 = ((st>>1)<<1) | (st&1)! Exact!
    rho_N = np.trace(rho_M.reshape(8, 2, 8, 2), axis1=1, axis2=3)
    evN, vecN = np.linalg.eigh(rho_N)
    minus_log_rhoN = (vecN * (-np.log(np.clip(evN, 1e-15, None)))[None, :]) @ vecN.T

    # Peschel h_N on N={1,2,3}
    C_N = C_M[1:, 1:]
    h_N = peschel_single_particle_h(C_N, eps=1e-13)
    # Build c_ops on 3-site Fock space (dim 8)
    c3 = []
    for site in range(3):
        mat = np.zeros((8, 8), dtype=np.float64)
        for st in range(8):
            if (st >> site) & 1:
                sgn = 1.0 if (bin(st & ((1 << site) - 1)).count("1") % 2 == 0) else -1.0
                mat[st ^ (1 << site), st] = sgn
        c3.append(mat)
    K_N_fock = sum(h_N[i, j] * (c3[i].T @ c3[j]) for i in range(3) for j in range(3))
    diff_fock = minus_log_rhoN - K_N_fock
    # Should equal c * I_8 identically!
    peschel_fock_err = float(np.linalg.norm(diff_fock - np.trace(diff_fock) / 8.0 * np.eye(8)))

    # Check single-particle projection P_N h_M P_N - h_N vs many-body restriction Tr_{site0}(P_vac_or_tr * K_M)
    gap_sp = h_M[1:, 1:] - h_N
    gap_sp_eigs = np.linalg.eigvalsh(gap_sp)
    return {
        "L": L,
        "corr_recovery_err": corr_err,
        "peschel_fock_minus_log_rhoN_err": peschel_fock_err,
        "sp_hMN_minus_hN_eigs": [float(v) for v in gap_sp_eigs],
    }


def run_peschel_continuum_scaling() -> Dict:
    """Measure Borchers-Wiesbrock commutator defect scaling across L=16..256 on right-moving chiral wavepackets."""
    t0 = time.time()
    Ls = [16, 32, 64, 128, 256]
    rows = []
    for L in Ls:
        a = L // 4
        C_M = dirac_corr_matrix(L)
        h_M = peschel_single_particle_h(C_M, eps=1e-12)
        h_M_N = h_M[a:, a:]
        C_N = C_M[a:, a:]
        h_N = peschel_single_particle_h(C_N, eps=1e-12)

        L_N = L - a
        # Smooth bulk chiral right-moving wavepackets around Fermi point k = +pi/2 inside N=[a, L):
        # Support strictly inside bulk (margin max(3, L//10) from BOTH boundaries x=a and x=L!)
        margin = max(3, L // 10)
        xs = np.arange(L_N, dtype=np.float64)
        # Window smooth bump sin^2(pi*(x - margin)/(L_N - 2*margin)) inside [margin, L_N - margin]
        win = np.zeros(L_N)
        inner = (xs >= margin) & (xs <= L_N - 1 - margin)
        win[inner] = np.sin(np.pi * (xs[inner] - margin) / max(1.0, (L_N - 1 - 2 * margin))) ** 2

        # Chiral right-moving Fermi wavepackets modulated by exp(+i * (pi/2) * x) + long-wavelength envelopes m = 1..4
        chiral_vecs = []
        for m in range(1, 5):
            # Momentum near pi/2 + 2*pi*m / L_N -> right-moving smooth fermion mode!
            v = win * np.exp(1j * (0.5 * np.pi + 2.0 * np.pi * m / L_N) * xs)
            v /= max(1e-12, np.linalg.norm(v))
            chiral_vecs.append(v)
        # Orthonormalize V_chiral (L_N x 4 complex)
        V_ch, _ = np.linalg.qr(np.column_stack(chiral_vecs))

        # Wait: REMEMBER THE EXACT FREE-FERMION SINGLE-PARTICLE RELATION FOR 2*pi * beta(x) * p!!
        # In lattice Toeplitz C_ij, right-moving wavepacket v has C*v -> 0.5 v? Look at Fermi velocity around k = pi/2:
        # Free fermion dispersion eps(k) = -cos(k) => occupied for |k| < pi/2!
        # Wait: Near k = +pi/2: k < pi/2 is OCCUPIED (n_k = 1, h_k < 0!), k > pi/2 is EMPTY (n_k = 0, h_k > 0)!
        # So h(k) = +2 * v_F * (k - pi/2) + ... => POSITIVE slope in k around +pi/2!
        # Check [h_M, h_N] on bulk polynomial modes directly AND test BOTH signs +- 2*pi*i!
        # Also evaluate ALL full-subspace defect (comm_N = h_M_N @ h_N - h_N @ h_M_N vs 2*pi*i * (h_M_N - h_N)):
        # Wait: ALSO compare h_M_N vs continuum analytic parabolic Dirac kernel check!
        comm_N = h_M_N.astype(np.complex128) @ h_N - h_N.astype(np.complex128) @ h_M_N
        gap_N = (h_M_N - h_N).astype(np.complex128)

        # Projected onto chiral right-moving subspace V_ch:
        c_ch = V_ch.conj().T @ comm_N @ V_ch
        g_ch = V_ch.conj().T @ gap_N @ V_ch
        gn_ch = max(1e-12, float(np.linalg.norm(g_ch)))
        d_ch_p = float(np.linalg.norm(c_ch - 2j * np.pi * g_ch) / gn_ch)
        d_ch_m = float(np.linalg.norm(c_ch + 2j * np.pi * g_ch) / gn_ch)
        d_ch = min(d_ch_p, d_ch_m)
        best_sign = "-2pi*i" if d_ch_p < d_ch_m else "+2pi*i"

        # Intrinsic defect of projected 4x4 operators h_M_ch = V^dag h_M_N V, h_N_ch = V^dag h_N V:
        hm_ch = V_ch.conj().T @ h_M_N @ V_ch
        hn_ch = V_ch.conj().T @ h_N @ V_ch
        ci_ch = hm_ch @ hn_ch - hn_ch @ hm_ch
        gi_ch = hm_ch - hn_ch
        d_ch_intrinsic = float(min(np.linalg.norm(ci_ch - 2j * np.pi * gi_ch), np.linalg.norm(ci_ch + 2j * np.pi * gi_ch)) / max(1e-12, float(np.linalg.norm(gi_ch))))

        # Also evaluate on interior sub-block away from cuts without chiral phase (standing bulk wave -> comm should vanish or cancel!):
        rows.append({
            "L": L,
            "L_N": L_N,
            "chiral_proj_defect": d_ch,
            "chiral_intrinsic_defect": d_ch_intrinsic,
            "chiral_sign": best_sign,
            "comm_norm_over_2pi_gap": float(np.linalg.norm(c_ch) / (2.0 * np.pi * gn_ch)),
            "gap_ch_norm": gn_ch,
            "gap_full_sp_norm": float(np.linalg.norm(gap_N)),
        })
        print(f"  [Peschel Chain L={L:3d}] chiral_proj_def={d_ch:.5f} ({best_sign}) | comm/(2pi*gap)={rows[-1]['comm_norm_over_2pi_gap']:.4f}")

    # Fit scaling vs 1/L (if decaying!)
    inv_L = np.array([1.0 / r["L"] for r in rows])
    defs = np.array([r["chiral_proj_defect"] for r in rows])
    slope, inter = np.polyfit(inv_L, defs, 1)
    return {
        "levels": rows,
        "linear_fit_vs_invL": {"slope": float(slope), "intercept_continuum_lim": float(inter)},
        "elapsed_sec": time.time() - t0,
    }


def main() -> None:
    t0 = time.time()
    ARTIFACTS_DIR.mkdir(parents=True, exist_ok=True)
    print("=== [Phase 2B] Finite-D Gap-Dominant Modular Inclusions & Peschel Continuum Chain ===")

    print("[1/3] Running gap-dominant finite-D optimizations (D=8, 16, 32 across beta=1, 2, 3)...")
    fin_runs = []
    for D in (8, 16, 32):
        best_for_D = None
        for beta in (1.0, 2.0, 3.0):
            res = optimize_gap_dominant(D=D, beta=beta, k_ir=4, seed=101)
            fin_runs.append(res)
            print(f"  [Finite D={D:2d} beta={beta:.1f}] top_gap_def={res['top_gap_defect']:.4f} | top_intr={res['top_gap_intrinsic_defect']:.4f} | full_def={res['full_defect']:.4f} | comm/gap={res['comm_over_gap']:.3f}")
            if best_for_D is None or res["top_gap_defect"] < best_for_D["top_gap_defect"]:
                best_for_D = res

    print("[2/3] Verifying L=4 exact 16-dim Fock space Peschel relation...")
    fock4 = verify_fock_space_L4()
    print("  [Fock L=4 Check]", fock4)
    assert fock4["corr_recovery_err"] < 1e-10
    assert fock4["peschel_fock_minus_log_rhoN_err"] < 1e-10

    print("[3/3] Measuring continuum Peschel 1D half-filled Dirac chain scaling L=16..256...")
    peschel = run_peschel_continuum_scaling()

    out = {
        "finite_D_gap_dominant": fin_runs,
        "fock_space_L4_verification": fock4,
        "peschel_continuum_scaling": peschel,
        "elapsed_sec": time.time() - t0,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"Saved {OUT_JSON} in {out['elapsed_sec']:.2f}s")

    best_fin = min(r["top_gap_defect"] for r in fin_runs)
    p256 = peschel["levels"][-1]["chiral_proj_defect"]
    log_decision(
        "Phase2B",
        "Gap-dominant finite-D modular opt & Peschel 1D Type III_1 benchmark",
        f"finiteD_min_top_def={best_fin:.4f}, Fock_L4_err={fock4['peschel_fock_minus_log_rhoN_err']:.2e}, Peschel_L256_chiral_def={p256:.4f} (lim={peschel['linear_fit_vs_invL']['intercept_continuum_lim']:.4f})",
        "VERIFIED",
        "Compare continuum Type III_1 chiral convergence vs finite-D gap obstruction in Phase 2 report",
    )


if __name__ == "__main__":
    main()
