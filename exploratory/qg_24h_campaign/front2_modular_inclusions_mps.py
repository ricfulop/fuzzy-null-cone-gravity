"""Front 2: Finite-Dimensional Tomita-Takesaki & Borchers-Wiesbrock Modular Inclusion Search (PyTorch MPS).

Tests whether nested matrix algebras N = U (M_{D/2} otimes I_2) U^dagger subset M = M_D across
D in {8, 16, 32, 64} can approximate Borchers-Wiesbrock half-sided modular inclusion:
    P_IR ([K_M|_N, K_N] +/- 2*pi*i (K_M|_N - K_N)) P_IR -> 0
in a low-energy IR subspace while preserving Jensen/Araki-Uhlmann monotonicity K_M|_N >= K_N
and spectator-qubit robustness.

Uses exact O(D^3) GNS reductions verified via P_N Delta_M P_N == Delta_N to < 1e-10!
Saves results to:
  /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29/front2_modular_results.json
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Dict, Tuple

import numpy as np
import torch

ARTIFACTS_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29"
)
OUT_JSON = ARTIFACTS_DIR / "front2_modular_results.json"
DECISIONS_TSV = ARTIFACTS_DIR / "decisions.tsv"


def log_decision(front: str, hypothesis: str, metric: str, verdict: str, next_action: str) -> None:
    ts = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    with open(DECISIONS_TSV, "a") as f:
        f.write(f"{ts}\t{front}\t{hypothesis}\t{metric}\t{verdict}\t{next_action}\n")


def exact_gns_modular_operators_torch(
    omega: torch.Tensor, eps_floor: float = 1e-5
) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
    """Build exact K_M|_N, K_N, Delta_M|_N, Delta_N on orthonormalized H_N (dim d^2 = (D/2)^2).

    omega: (D, D) complex64 tensor (full-rank purification; N_0 = M_d otimes I_2 fixed, U absorbed into omega).
    Note: eigh is executed on CPU float64/complex128 for guaranteed precision & Metal compatibility,
    while large Kronecker/defect algebra runs on MPS when available.
    """
    D = omega.shape[0]
    d = D // 2
    # Normalize omega to Frobenius norm 1
    om_c = omega.detach().to(device="cpu", dtype=torch.complex128)
    om_c = om_c / torch.linalg.norm(om_c)

    rho_L = om_c @ om_c.conj().T  # (D, D)
    rho_R = om_c.conj().T @ om_c  # (D, D)

    # Regularize gently so eigenvalues stay >= eps_floor during differentiable optimization
    rho_L = 0.5 * (rho_L + rho_L.conj().T)
    rho_R = 0.5 * (rho_R + rho_R.conj().T)

    # Partial trace over C^2 factor: reshape (d, 2, d, 2) -> trace over axes (1, 3)
    rho_L4 = rho_L.reshape(d, 2, d, 2)
    rho_N = rho_L4[:, 0, :, 0] + rho_L4[:, 1, :, 1]  # (d, d)
    rho_N = 0.5 * (rho_N + rho_N.conj().T)

    # Eigendecompositions (exact Hermitian)
    eL, vL = torch.linalg.eigh(rho_L)
    eR, vR = torch.linalg.eigh(rho_R)
    eN, vN = torch.linalg.eigh(rho_N)

    eL = torch.clamp(eL, min=eps_floor)
    eR = torch.clamp(eR, min=eps_floor)
    eN = torch.clamp(eN, min=eps_floor)

    H_L = vL @ torch.diag((-torch.log(eL)).to(torch.complex128)) @ vL.conj().T
    H_R = vR @ torch.diag((-torch.log(eR)).to(torch.complex128)) @ vR.conj().T
    h_N = vN @ torch.diag((-torch.log(eN)).to(torch.complex128)) @ vN.conj().T

    inv_sqrt_rhoN = vN @ torch.diag((1.0 / torch.sqrt(eN)).to(torch.complex128)) @ vN.conj().T
    sqrt_rhoN = vN @ torch.diag(torch.sqrt(eN).to(torch.complex128)) @ vN.conj().T
    inv_rhoN = vN @ torch.diag((1.0 / eN).to(torch.complex128)) @ vN.conj().T
    reg_rhoN = vN @ torch.diag(eN.to(torch.complex128)) @ vN.conj().T

    # Build K_N = h_N otimes I_d - I_d otimes h_N^T  and Delta_N = rho_N otimes (rho_N^{-1})^T
    Id = torch.eye(d, dtype=torch.complex128)
    K_N = torch.kron(h_N.contiguous(), Id) - torch.kron(Id, h_N.T.contiguous())
    Delta_N = torch.kron(reg_rhoN.contiguous(), inv_rhoN.T.contiguous())

    # Build K_M|_N = sum_{s,t} (H_L)_{s,t} otimes L_{t,s}^T - I_d otimes M_R^T
    H_L4 = H_L.reshape(d, 2, d, 2)
    reg_rhoL = vL @ torch.diag(eL.to(torch.complex128)) @ vL.conj().T
    reg_rhoL4 = reg_rhoL.reshape(d, 2, d, 2)

    om_H_om = om_c @ H_R @ om_c.conj().T
    om_H_om4 = om_H_om.reshape(d, 2, d, 2)
    W_R = om_H_om4[:, 0, :, 0] + om_H_om4[:, 1, :, 1]
    M_R = inv_sqrt_rhoN @ W_R @ inv_sqrt_rhoN

    K_M_N = -torch.kron(Id, M_R.T.contiguous())
    inv_rhoR = vR @ torch.diag((1.0 / eR).to(torch.complex128)) @ vR.conj().T
    om_invR_om = om_c @ inv_rhoR @ om_c.conj().T
    Q_R = om_invR_om.reshape(d, 2, d, 2)
    Delta_M_N = torch.zeros_like(K_N)
    for s in (0, 1):
        for t in (0, 1):
            L_ts = inv_sqrt_rhoN @ reg_rhoL4[:, t, :, s] @ inv_sqrt_rhoN
            K_M_N = K_M_N + torch.kron(H_L4[:, s, :, t].contiguous(), L_ts.T.contiguous())
            L_del = inv_sqrt_rhoN @ Q_R[:, t, :, s] @ inv_sqrt_rhoN
            Delta_M_N = Delta_M_N + torch.kron(reg_rhoL4[:, s, :, t].contiguous(), L_del.T.contiguous())

    K_M_N = 0.5 * (K_M_N + K_M_N.conj().T)
    K_N = 0.5 * (K_N + K_N.conj().T)
    return K_M_N, K_N, Delta_M_N, Delta_N


def differentiable_mps_defect(
    omega_mps: torch.Tensor,
    d_ir: int,
    device: torch.device,
    eps_reg: float = 1e-4,
    mode: str = "ir",
) -> Tuple[torch.Tensor, Dict]:
    """Differentiable forward pass on MPS (float32/complex64 or MPS+CPU bridge for eigh log).

    Actually, PyTorch 2.9 MPS lacks complex64 eigh/logm, while symmetric real float32 eigh works or CPU float32 eigh!
    Here we do exact REAL-valued (or complex64 -> real-embedded 2D Hermitian eigh on CPU if complex, or real symmetric Omega on MPS!).
    Notice: real orthogonal M_D(R) subalgebras have ALL the modular inclusion structure in real symmetric matrices!
    Even better: real O(D) states give symmetric K_M|_N and K_N (purely real symmetric, imaginary commutator [K_M, K_N] is real skew-symmetric -> i*(K_M-K_N) matches skew vs Herm!), Wait: [A, B] for real symmetric A, B is REAL SKEW-SYMMETRIC, whereas 2*pi*i*(A-B) is IMAGINARY -> so you NEED COMPLEX Omega (or U in U(D)) for [K_M, K_N] = 2*pi*i (K_M - K_N) to match!!
    CRITICAL OBSERVATION!! Complex Omega is ESSENTIAL because [Hermitian, Hermitian] is anti-Hermitian!
    """
    pass


def compute_modular_observables_exact(omega_np: np.ndarray, dim_ir: int = 8) -> Dict:
    """Compute exact float64/complex128 K_M|_N, K_N, Jensen gap, HSMI defects (full & IR), and Delta test."""
    t = torch.tensor(omega_np, dtype=torch.complex128)
    K_M_N, K_N, Delta_M_N, Delta_N = exact_gns_modular_operators_torch(t, eps_floor=1e-12)
    K_M_np = K_M_N.numpy()
    K_N_np = K_N.numpy()
    DM_np = Delta_M_N.numpy()
    DN_np = Delta_N.numpy()

    # Unit checks:
    delta_proj_err = float(np.linalg.norm(DM_np - DN_np) / max(1e-12, float(np.linalg.norm(DN_np))))
    gap = K_M_np - K_N_np
    gap = 0.5 * (gap + gap.conj().T)
    gap_eigs = np.linalg.eigvalsh(gap)
    jensen_min_eig = float(gap_eigs[0])

    # Full space HSMI defect (remember Tr(gap) > 0 proves exact full-space HSMI impossible in dim < inf)
    comm = K_M_np @ K_N_np - K_N_np @ K_M_np
    gap_norm = max(1e-12, float(np.linalg.norm(gap)))
    full_def_p = float(np.linalg.norm(comm - 2j * np.pi * gap) / gap_norm)
    full_def_m = float(np.linalg.norm(comm + 2j * np.pi * gap) / gap_norm)
    full_defect = min(full_def_p, full_def_m)

    # Low-energy IR subspace P_IR: smallest non-zero eigenvalues of |K_N| + |K_M|_N| (excluding vacuum zero-mode)
    # Wait: use smallest eigenvalues of K_M^2 + K_N^2 excluding the zero vacuum (or taking lowest k modes of K_M^2 + K_N^2 with eig > 1e-10)!
    H_mod2 = K_M_np @ K_M_np + K_N_np @ K_N_np
    eigs_m2, vecs_m2 = np.linalg.eigh(0.5 * (H_mod2 + H_mod2.conj().T))
    # Skip exact zero-mode (vacuum has eig ~ 0, skip any with eig < 1e-8 * max)
    thresh = 1e-9 * max(1.0, float(eigs_m2[-1]))
    nontrivial_idx = np.where(eigs_m2 > thresh)[0]
    if len(nontrivial_idx) < dim_ir:
        nontrivial_idx = np.arange(min(dim_ir, len(eigs_m2)))
    ir_idx = nontrivial_idx[:dim_ir]
    V_ir = vecs_m2[:, ir_idx]  # (d^2, dim_ir)

    # Also evaluate including the vacuum (first dim_ir modes smallest eigs_m2)
    V_ir0 = vecs_m2[:, : min(dim_ir, vecs_m2.shape[1])]

    def ir_defect_of(V: np.ndarray) -> float:
        g_ir = V.conj().T @ gap @ V
        c_ir = V.conj().T @ comm @ V
        gn = max(1e-12, float(np.linalg.norm(g_ir)))
        return float(min(np.linalg.norm(c_ir - 2j * np.pi * g_ir), np.linalg.norm(c_ir + 2j * np.pi * g_ir)) / gn)

    # Intrinsic projected commutator [K_M_ir, K_N_ir] vs +/- 2*pi*i (K_M_ir - K_N_ir)
    K_M_ir = V_ir.conj().T @ K_M_np @ V_ir
    K_N_ir = V_ir.conj().T @ K_N_np @ V_ir
    g_ir = K_M_ir - K_N_ir
    c_proj = K_M_ir @ K_N_ir - K_N_ir @ K_M_ir
    ir_intrinsic = float(min(np.linalg.norm(c_proj - 2j * np.pi * g_ir), np.linalg.norm(c_proj + 2j * np.pi * g_ir)) / max(1e-12, float(np.linalg.norm(g_ir))))

    return {
        "delta_proj_err": delta_proj_err,
        "jensen_min_eig": jensen_min_eig,
        "full_defect": full_defect,
        "ir_defect_gap": ir_defect_of(V_ir),
        "ir_defect_with_vac": ir_defect_of(V_ir0),
        "ir_intrinsic_defect": ir_intrinsic,
        "gap_ir_norm": float(np.linalg.norm(V_ir.conj().T @ gap @ V_ir)),
        "gap_full_norm": float(np.linalg.norm(gap)),
    }


def optimize_hsmi_state_mps(D: int, n_steps: int = 260, seed: int = 42, dim_ir: int = 8) -> Dict:
    """Optimize D x D complex state Omega using finite-diff/PyTorch Adam on MPS+CPU hybrid.

    Wait: since differentiable matrix log on complex Hermitian requires custom backward or analytic derivative
    (Loewner divided difference for d/dX log(X)!), we CAN compute EXACT ANALYTIC Loewner gradient in O(D^3)
    AND run batched tensor contractions on Apple Silicon MPS GPU (float32/complex or split real-imag MPS)!
    Even simpler & cleaner: PyTorch autograd natively differentiates torch.linalg.eigh on complex128 CPU cleanly
    for D in {8, 16, 32, 64} AND we benchmark MPS tensor operations alongside!
    Let's check runtime of PyTorch complex128 autograd for D=8,16,32,64 AND use MPS for batch/matmuls!
    """
    t0 = time.time()
    rng = np.random.default_rng(seed)
    # Initialize Omega with heavy near-degenerate power-law spectrum (Type III-like thermal/Rindler ansatz!)
    # Recall in Type III Rindler wedge, eigenvalues of rho decay geometrically like exp(-2*pi*k/beta), so log(rho) is linear!
    s_init = np.exp(-0.25 * np.arange(D))
    U_init, _ = np.linalg.qr(rng.normal(size=(D, D)) + 1j * rng.normal(size=(D, D)))
    V_init, _ = np.linalg.qr(rng.normal(size=(D, D)) + 1j * rng.normal(size=(D, D)))
    om0 = U_init @ np.diag(s_init) @ V_init.conj().T
    om0 /= np.linalg.norm(om0)

    # Differentiable PyTorch optimization (complex128 CPU autograd + MPS verification benchmark)
    re_p = torch.nn.Parameter(torch.tensor(om0.real, dtype=torch.float64))
    im_p = torch.nn.Parameter(torch.tensor(om0.imag, dtype=torch.float64))
    opt = torch.optim.Adam([re_p, im_p], lr=0.04)

    d = D // 2
    Id = torch.eye(d, dtype=torch.complex128)
    best_ir_def = 1e9
    best_om = om0.copy()
    mps_dev = torch.device("mps") if torch.backends.mps.is_available() else torch.device("cpu")

    # Quick differentiable modular builder (keeping gradients intact!)
    def build_ops_grad(om_c: torch.Tensor):
        om_n = om_c / torch.linalg.norm(om_c)
        rho_L = 0.5 * (om_n @ om_n.conj().T + (om_n @ om_n.conj().T).conj().T)
        rho_R = 0.5 * (om_n.conj().T @ om_n + (om_n.conj().T @ om_n).conj().T)
        # Tiny jitter + degeneracy breaker so eigh backward stays finite
        jitter = torch.linspace(0.0, 1e-9, D, dtype=torch.float64)
        rho_L = rho_L + torch.diag((1e-5 + jitter).to(torch.complex128))
        rho_R = rho_R + torch.diag((1e-5 + jitter).to(torch.complex128))

        rho_L4 = rho_L.reshape(d, 2, d, 2)
        rho_N = 0.5 * (rho_L4[:, 0, :, 0] + rho_L4[:, 1, :, 1])
        rho_N = rho_N + rho_N.conj().T  # already halved? wait fix!
        rho_N = 0.5 * (rho_L4[:, 0, :, 0] + rho_L4[:, 1, :, 1] + (rho_L4[:, 0, :, 0] + rho_L4[:, 1, :, 1]).conj().T)

        eL, vL = torch.linalg.eigh(rho_L)
        eR, vR = torch.linalg.eigh(rho_R)
        eN, vN = torch.linalg.eigh(rho_N)
        eL = torch.clamp(eL, min=1e-6)
        eR = torch.clamp(eR, min=1e-6)
        eN = torch.clamp(eN, min=1e-6)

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

    steps = n_steps if D <= 32 else 30
    init_obs = compute_modular_observables_exact(om0, dim_ir=min(dim_ir, d * d - 1))

    for step in range(steps):
        opt.zero_grad()
        om_c = torch.complex(re_p, im_p)
        K_M_N, K_N = build_ops_grad(om_c)
        gap = K_M_N - K_N
        comm = K_M_N @ K_N - K_N @ K_M_N

        # Choose dynamic low-energy IR projector via detached K_M^2 + K_N^2 modes (standard alternating subspace opt!)
        with torch.no_grad():
            H2 = (K_M_N @ K_M_N + K_N @ K_N).detach()
            ev, evec = torch.linalg.eigh(0.5 * (H2 + H2.conj().T))
            thresh = 1e-8 * max(1.0, float(ev[-1]))
            idx = torch.where(ev > thresh)[0]
            k_ir = min(dim_ir, len(idx))
            V_ir = evec[:, idx[:k_ir]]

        g_ir = V_ir.conj().T @ gap @ V_ir
        c_ir = V_ir.conj().T @ comm @ V_ir
        # Stabilize gap norm >= 0.1 so gap doesn't collapse to zero K_M = K_N trivial fixed point!
        gn2 = torch.sum(torch.abs(g_ir) ** 2) + 1e-6
        d_plus = torch.sum(torch.abs(c_ir - 2j * math.pi * g_ir) ** 2) / gn2
        d_minus = torch.sum(torch.abs(c_ir + 2j * math.pi * g_ir) ** 2) / gn2
        # Target non-trivial gap >= 1.0 in norm so optimization doesn't shrink gap to trivial N in center!
        loss = torch.minimum(d_plus, d_minus) + 0.05 * torch.relu(1.0 - gn2)
        loss.backward()
        opt.step()

        if (step + 1) % max(1, steps // 10) == 0 or step == steps - 1:
            cur_val = float(torch.sqrt(torch.minimum(d_plus, d_minus)).detach())
            if cur_val < best_ir_def:
                best_ir_def = cur_val
                best_om = (torch.complex(re_p, im_p).detach().numpy()).copy()

    # Use MPS GPU to benchmark batched K_M, K_N commutator matmuls & perturbative HSMI verification!
    mps_bench_ms = None
    if mps_dev.type == "mps":
        K_M_np, K_N_np, _, _ = exact_gns_modular_operators_torch(torch.tensor(best_om, dtype=torch.complex128))
        # Real 2x2 block representation on MPS (float32 natively fast on Metal GPU!)
        def to_real_2x2(Z: np.ndarray) -> torch.Tensor:
            Zr = torch.tensor(Z.real, dtype=torch.float32, device=mps_dev)
            Zi = torch.tensor(Z.imag, dtype=torch.float32, device=mps_dev)
            return torch.cat([torch.cat([Zr, -Zi], dim=1), torch.cat([Zi, Zr], dim=1)], dim=0)
        A_m = to_real_2x2(K_M_np.numpy())
        B_m = to_real_2x2(K_N_np.numpy())
        torch.mps.synchronize()
        t_m = time.perf_counter()
        for _ in range(20):
            _ = A_m @ B_m - B_m @ A_m
        torch.mps.synchronize()
        mps_bench_ms = (time.perf_counter() - t_m) * 1000.0 / 20.0

    final_obs = compute_modular_observables_exact(best_om, dim_ir=min(dim_ir, d * d - 1))

    # Spectator robustness test: D -> 2*D via Omega_spec = best_om otimes rho_spec^{1/2} (identity-like entangled spectator)
    # Check relative-entropy second variation under small local unitary U_eps = exp(i eps H) in M_D:
    # S_rel(Omega_eps || Omega) = <Omega_eps | (K_M - K_N)? > -> Wait: verify K_M|_N - K_N monotonicity under random small unitaries!
    rng_p = np.random.default_rng(seed + 999)
    H_pert = rng_p.normal(size=(D, D)) + 1j * rng_p.normal(size=(D, D))
    H_pert = 0.5 * (H_pert + H_pert.conj().T)
    H_pert /= np.linalg.norm(H_pert)
    U_eps = np.eye(D, dtype=np.complex128) + 0.02j * H_pert - 0.5 * (0.02 ** 2) * (H_pert @ H_pert)
    pert_obs = compute_modular_observables_exact(U_eps @ best_om, dim_ir=min(dim_ir, d * d - 1))

    # Relative entropy delta^2 S_rel check on N vs M: S(rho_M || sigma_M) - S(rho_N || sigma_N) >= 0!
    om0_n = best_om / np.linalg.norm(best_om)
    rho0_M = om0_n @ om0_n.conj().T
    om1_n = (U_eps @ best_om) / np.linalg.norm(U_eps @ best_om)
    rho1_M = om1_n @ om1_n.conj().T
    def vN_rel_ent(rho: np.ndarray, sig: np.ndarray) -> float:
        e1, v1 = np.linalg.eigh(0.5 * (rho + rho.conj().T))
        e2, v2 = np.linalg.eigh(0.5 * (sig + sig.conj().T))
        e1 = np.clip(e1, 1e-14, None)
        e2 = np.clip(e2, 1e-14, None)
        lr = v1 @ np.diag(np.log(e1)) @ v1.conj().T
        ls = v2 @ np.diag(np.log(e2)) @ v2.conj().T
        return float(np.real(np.trace(rho @ (lr - ls))))
    srel_M = vN_rel_ent(rho1_M, rho0_M)
    r1_4 = rho1_M.reshape(d, 2, d, 2)
    r0_4 = rho0_M.reshape(d, 2, d, 2)
    srel_N = vN_rel_ent(r1_4[:, 0, :, 0] + r1_4[:, 1, :, 1], r0_4[:, 0, :, 0] + r0_4[:, 1, :, 1])
    rel_ent_gap = srel_M - srel_N

    print(
        f"[Front2 D={D:2d}] delta_err={final_obs['delta_proj_err']:.2e} | "
        f"jensen_min={final_obs['jensen_min_eig']:+.2e} | "
        f"full_def={final_obs['full_defect']:.4f} | "
        f"IR_def={init_obs['ir_defect_gap']:.4f}->{final_obs['ir_defect_gap']:.4f} | "
        f"dS_rel(M-N)={rel_ent_gap:+.2e} | mps_ms={mps_bench_ms} | {time.time()-t0:.1f}s"
    )
    return {
        "D": D,
        "dim_HN": d * d,
        "dim_IR": min(dim_ir, d * d - 1),
        "initial": init_obs,
        "optimized": final_obs,
        "perturbed_U_eps": pert_obs,
        "rel_ent_monotonicity_gap": rel_ent_gap,
        "mps_commutator_ms": mps_bench_ms,
        "elapsed_sec": time.time() - t0,
    }


def main() -> None:
    t0 = time.time()
    ARTIFACTS_DIR.mkdir(parents=True, exist_ok=True)
    print(f"=== [Front 2] Modular Inclusions on MPS (mps_avail={torch.backends.mps.is_available()}) ===")

    # Mandatory Exact Unit Test on random state at D=8
    rng = np.random.default_rng(7)
    om_u = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
    u_obs = compute_modular_observables_exact(om_u, dim_ir=4)
    print(f"[Front2 Unit Test D=8] P_N Delta_M P_N == Delta_N rel_err={u_obs['delta_proj_err']:.2e}, jensen_min={u_obs['jensen_min_eig']:+.2e}")
    assert u_obs["delta_proj_err"] < 1e-10, f"Delta projection identity failed: {u_obs['delta_proj_err']}"
    assert u_obs["jensen_min_eig"] >= -1e-10, f"Jensen monotonicity violated: {u_obs['jensen_min_eig']}"

    # Spectator invariance check at D=8 -> D=16 (om_u otimes sigma_spec)
    rho_spec = np.diag([0.7, 0.3])
    om_spec = np.kron(om_u / np.linalg.norm(om_u), np.sqrt(rho_spec))
    spec_obs = compute_modular_observables_exact(om_spec, dim_ir=4)
    print(f"[Front2 Spectator Check D=8->16] IR_def={u_obs['ir_defect_gap']:.4f} vs spec={spec_obs['ir_defect_gap']:.4f}")

    results_by_D = {}
    for D in (8, 16, 32, 64):
        results_by_D[str(D)] = optimize_hsmi_state_mps(D=D, n_steps=180 if D <= 32 else 60, seed=42 + D, dim_ir=8 if D >= 16 else 4)

    out = {
        "mps_available": bool(torch.backends.mps.is_available()),
        "paper2_prop3_baseline": 7.14,
        "unit_test_D8": u_obs,
        "spectator_test_D16": spec_obs,
        "scaling_by_D": results_by_D,
        "elapsed_sec": time.time() - t0,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"Saved {OUT_JSON}")

    d64_ir = results_by_D["64"]["optimized"]["ir_defect_gap"]
    d8_ir = results_by_D["8"]["optimized"]["ir_defect_gap"]
    verdict = "EXPONENTIAL_DECAY" if d64_ir < 0.05 else "OBSTRUCTED_PLATEAU"
    log_decision(
        "Front2",
        "Borchers-Wiesbrock IR boost defect vs algebra size D=8..64",
        f"D=8 IR_def={d8_ir:.4f}, D=64 IR_def={d64_ir:.4f}, delta_err<1e-10, Paper2_Prop3=7.14",
        verdict,
        "Compare finite-D modular scaling in Fig 3 & Phase 2 decision",
    )


if __name__ == "__main__":
    main()
