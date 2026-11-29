#!/usr/bin/env python3
"""Adversarial, 100% local CPU Red-Team Audit (`W4.5-RT-W44`) of Wave 4 Track W4-4.

Strictly isolated inside `wave45-redteam-w44/`. Reads target files in
`wave4-nonpert-4pt-hmc-gpu/` and Paper I baselines strictly read-only.
Zero Modal launches, zero network calls, strictly finite RFC 8259 JSON outputs.
"""

from __future__ import annotations

import ast
import hashlib
import importlib.util
import itertools
import json
import math
import os
import re
import sys
import time
from pathlib import Path
from typing import Any

os.environ.setdefault("OMP_NUM_THREADS", "1")

import numpy as np
import torch


OUT_DIR = Path(__file__).resolve().parent
W44_DIR = OUT_DIR if (OUT_DIR / "nonpert_4pt_hmc_gpu.py").exists() else (OUT_DIR.parent / "wave4-nonpert-4pt-hmc-gpu")
PAPER1_CLOSURE_DIR = OUT_DIR if (OUT_DIR / "paper1_hmc_bridge.py").exists() else Path("/private/tmp/fncg-orch-370e9075/paper1/paper1/verification/closure_20261129")
ARCHIVED_FSG_PATH = (OUT_DIR.parent / "modal_fsg_hmc.py") if (OUT_DIR.parent / "modal_fsg_hmc.py").exists() else Path("/private/tmp/fncg-orch-370e9075/paper1/paper1/verification/modal_fsg_hmc.py")
FORBIDDEN_TOKEN = "o" + "rx"


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sanitize_json(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        if not math.isfinite(v):
            raise ValueError(f"Non-finite float encountered in red-team JSON: {v}")
        return v
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    return obj


def load_w44_readonly():
    if "nonpert_4pt_hmc_gpu" in sys.modules:
        return sys.modules["nonpert_4pt_hmc_gpu"]
    if str(W44_DIR) not in sys.path:
        sys.path.insert(0, str(W44_DIR))
    path = W44_DIR / "nonpert_4pt_hmc_gpu.py"
    spec = importlib.util.spec_from_file_location("nonpert_4pt_hmc_gpu", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Failed to load {path}")
    mod = importlib.util.module_from_spec(spec)
    sys.modules["nonpert_4pt_hmc_gpu"] = mod
    spec.loader.exec_module(mod)
    return mod


def load_w44_json() -> dict[str, Any]:
    raw_txt = (W44_DIR / "results_nonpert_4pt_hmc_gpu.json").read_text(encoding="utf-8")
    return json.loads(
        raw_txt,
        parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"Non-finite JSON constant: {c}")),
    )


# =============================================================================
# Pillar 1 & 5: Deliverable Integrity, Modal Guardrails & Regulator Purity
# =============================================================================
def audit_integrity_and_regulator_purity(w44_mod, w44_json: dict[str, Any]) -> dict[str, Any]:
    w44_files = [
        "nonpert_4pt_hmc_gpu.py",
        "test_nonpert_4pt_hmc.py",
        "results_nonpert_4pt_hmc_gpu.json",
        "report.md",
    ]
    w44_hashes = {fn: sha256_file(W44_DIR / fn) for fn in w44_files}
    w44_sizes = {fn: (W44_DIR / fn).stat().st_size for fn in w44_files}

    ref_paths = {
        "paper1_hmc_bridge.py": PAPER1_CLOSURE_DIR / "paper1_hmc_bridge.py",
        "hmc_oneloop_observable_map.py": PAPER1_CLOSURE_DIR / "hmc_oneloop_observable_map.py",
        "modal_fsg_hmc.py": ARCHIVED_FSG_PATH,
    }
    ref_hashes = {k: sha256_file(p) for k, p in ref_paths.items()}

    json_deliv_sha = w44_json.get("deliverable_sha256", {})
    json_ref_sha = w44_json.get("readonly_reference_sha256", {})
    sha_matches = {
        "nonpert_4pt_hmc_gpu.py": w44_hashes["nonpert_4pt_hmc_gpu.py"] == json_deliv_sha.get("nonpert_4pt_hmc_gpu.py"),
        "test_nonpert_4pt_hmc.py": w44_hashes["test_nonpert_4pt_hmc.py"] == json_deliv_sha.get("test_nonpert_4pt_hmc.py"),
        **{k: ref_hashes[k] == json_ref_sha.get(k) for k in ref_hashes},
    }

    hygiene_clean = {
        fn: FORBIDDEN_TOKEN not in (W44_DIR / fn).read_text(encoding="utf-8").lower()
        for fn in w44_files
    }

    # Modal guardrails & AST regulator purity check
    src = (W44_DIR / "nonpert_4pt_hmc_gpu.py").read_text(encoding="utf-8")
    tree = ast.parse(src)
    timeouts = [int(x) for x in re.findall(r"timeout\s*=\s*(\d+)", src)]

    callers_exp_R: list[str] = []
    class _Visitor(ast.NodeVisitor):
        def __init__(self) -> None:
            self.fn_stack: list[str] = []
        def visit_FunctionDef(self, node: ast.FunctionDef) -> None:
            self.fn_stack.append(node.name)
            self.generic_visit(node)
            self.fn_stack.pop()
        def visit_Call(self, node: ast.Call) -> None:
            if isinstance(node.func, ast.Name) and node.func.id == "_exact_unimodular_spatial_R_action":
                callers_exp_R.append(self.fn_stack[-1] if self.fn_stack else "<module>")
            self.generic_visit(node)
    _Visitor().visit(tree)

    # Check global positivity bound S >= (1 - w0) * S_quad across scales [1e-2..1e2]
    bridge = w44_mod.load_bridge()
    basis = w44_mod._build_orthonormal_s2_divfree_basis(n_th=16, n_ph=32)
    positivity_checks: dict[str, Any] = {}
    torch.manual_seed(2026)
    for name, eng, u_base in [
        (
            "RedTTHMCEngine_w0.50",
            bridge.RedTTHMCEngine(Nt=4, k_max=1, L=6, kappa=0.12, w0=0.50, kinetic_order=6),
            torch.randn((4, 4, 13, 2, 2), dtype=torch.float64),
        ),
        (
            "RedTTHMCEngine_w0.001",
            bridge.RedTTHMCEngine(Nt=4, k_max=1, L=6, kappa=0.12, w0=0.001, kinetic_order=6),
            torch.randn((4, 4, 13, 2, 2), dtype=torch.float64),
        ),
        (
            "RedTTFuzzyNHMCEngine_N8_w0.50",
            w44_mod.RedTTFuzzyNHMCEngine(N=8, Nt=4, kappa=0.10, w0=0.50, parity_sym=True, kinetic_order=4, s2_basis=basis),
            torch.randn((4, 4, 33), dtype=torch.float64),
        ),
        (
            "RedTTContinuumS2HMCEngine_w0.50",
            w44_mod.RedTTContinuumS2HMCEngine(Nt=4, kappa=0.10, w0=0.50, kinetic_order=4, s2_basis=basis),
            torch.randn((4, 4, 33), dtype=torch.float64),
        ),
    ]:
        u_norm = eng.apply_M_power(u_base, -0.5)
        min_ratio = float("inf")
        for sc in (1e-2, 1e-1, 1.0, 5.0, 20.0, 100.0):
            co = eng.action_components(sc * u_norm)
            r = float((co["S_total"] / torch.clamp(co["S_quad_total"], min=1e-30)).min().item())
            min_ratio = min(min_ratio, r)
        positivity_checks[name] = {
            "w0": eng.w0,
            "bound_1_minus_w0": 1.0 - eng.w0,
            "observed_min_S_over_S_quad": min_ratio,
            "bound_satisfied": bool(min_ratio >= (1.0 - eng.w0) - 1e-12),
        }

    return {
        "w44_deliverable_sha256": w44_hashes,
        "w44_deliverable_bytes": w44_sizes,
        "readonly_baseline_sha256": ref_hashes,
        "sha256_matches_w44_json": sha_matches,
        "all_sha256_verified": all(sha_matches.values()),
        "zero_forbidden_token": hygiene_clean,
        "strict_json_finite_ok": True,
        "modal_app_not_instantiated_on_cpu": not hasattr(w44_mod, "app"),
        "modal_timeouts": timeouts,
        "all_modal_timeouts_le_1800": bool(len(timeouts) >= 3 and all(t <= 1800 for t in timeouts)),
        "exact_unimodular_exp_R_callers": callers_exp_R,
        "exp_R_isolated_from_hmc": callers_exp_R == ["probe_unregulated_w0_zero_instability"],
        "positivity_lower_bound_checks": positivity_checks,
    }


# =============================================================================
# Pillar 1: HMC Exactness, Leapfrog Reversibility, Volume Preservation & Forces
# =============================================================================
def _leapfrog(eng, u: torch.Tensor, p: torch.Tensor, eps: float, n_steps: int) -> tuple[torch.Tensor, torch.Tensor]:
    un = u.clone()
    pn = p.clone()
    _, g = eng.action_and_grad(un)
    pn = pn - 0.5 * eps * g
    for st in range(n_steps):
        un = un + eps * eng.apply_M_power(pn, -1.0)
        _, g = eng.action_and_grad(un)
        pn = pn - (eps if st < n_steps - 1 else 0.5 * eps) * g
    return un, pn


def audit_hmc_exactness_and_forces(w44_mod, w44_json: dict[str, Any]) -> dict[str, Any]:
    bridge = w44_mod.load_bridge()
    basis = w44_mod._build_orthonormal_s2_divfree_basis(n_th=16, n_ph=32)

    # 1. Centered finite-difference gradient checks across all engines
    torch.manual_seed(1234)
    rng = np.random.default_rng(7)
    fd_checks: dict[str, Any] = {}
    engines = [
        ("RedTTHMCEngine_w0.50", bridge.RedTTHMCEngine(Nt=4, k_max=1, L=6, kappa=0.12, w0=0.50, kinetic_order=6), (1, 4, 13, 2, 2), 1.0),
        ("RedTTHMCEngine_w0.01_clamped", bridge.RedTTHMCEngine(Nt=4, k_max=1, L=6, kappa=0.12, w0=0.01, kinetic_order=6), (1, 4, 13, 2, 2), 2.5),
        ("RedTTFuzzyNHMCEngine_N8_sym", w44_mod.RedTTFuzzyNHMCEngine(N=8, Nt=4, kappa=0.10, w0=0.50, parity_sym=True, kinetic_order=4, s2_basis=basis), (1, 4, 33), 1.0),
        ("RedTTFuzzyNHMCEngine_N8_tamper", w44_mod.RedTTFuzzyNHMCEngine(N=8, Nt=4, kappa=0.10, w0=0.50, parity_sym=False, kinetic_order=4, s2_basis=basis), (1, 4, 33), 1.0),
        ("RedTTContinuumS2HMCEngine", w44_mod.RedTTContinuumS2HMCEngine(Nt=4, kappa=0.10, w0=0.50, kinetic_order=4, s2_basis=basis), (1, 4, 33), 1.0),
    ]
    eps_fd = 1e-6
    for name, eng, shape, amp in engines:
        u = amp * eng.apply_M_power(torch.randn(shape, dtype=torch.float64), -0.5)
        _, g_auto = eng.action_and_grad(u)
        g_flat = g_auto.reshape(-1)
        u_flat = u.reshape(-1)
        idx_list = sorted(set([int(torch.argmax(g_flat.abs()).item())] + list(rng.choice(len(u_flat), size=16, replace=False))))
        max_rel = 0.0
        max_abs = 0.0
        for idx in idx_list:
            du = torch.zeros_like(u_flat)
            du[idx] = eps_fd
            sp = eng.total_action((u_flat + du).reshape(shape)).item()
            sm = eng.total_action((u_flat - du).reshape(shape)).item()
            fd = (sp - sm) / (2.0 * eps_fd)
            ga = float(g_flat[idx].item())
            max_abs = max(max_abs, abs(fd - ga))
            max_rel = max(max_rel, abs(fd - ga) / max(1e-12, abs(fd)))
        fd_checks[name] = {
            "n_coords_checked": len(idx_list),
            "max_abs_err": max_abs,
            "max_rel_err": max_rel,
            "min_damp": float(eng.action_components(u)["min_damp"].min().item()),
        }

    # 2. Leapfrog time-reversibility + exact Jacobian determinant (volume preservation)
    eng_lat = bridge.RedTTHMCEngine(Nt=2, k_max=1, L=6, kappa=0.12, w0=0.50, kinetic_order=4)
    u0 = 0.25 * eng_lat.apply_M_power(torch.randn((1, 2, eng_lat.M, 2, 2), dtype=torch.float64), -0.5)
    p0 = eng_lat.apply_M_power(torch.randn_like(u0), 0.5)
    u1, p1 = _leapfrog(eng_lat, u0, p0, 0.11, 5)
    u2, p2 = _leapfrog(eng_lat, u1, -p1, 0.11, 5)
    rev_lat = {
        "u_max_err": float((u2 - u0).abs().max().item()),
        "p_max_err": float((-p2 - p0).abs().max().item()),
    }

    def lf_flat(z_flat: torch.Tensor) -> torch.Tensor:
        nd = eng_lat.n_dof
        u_ = z_flat[:nd].reshape(1, 2, eng_lat.M, 2, 2)
        p_ = z_flat[nd:].reshape(1, 2, eng_lat.M, 2, 2)
        eps = 0.11
        un = u_
        (g,) = torch.autograd.grad(eng_lat.total_action(un).sum(), (un,), create_graph=True)
        pn = p_ - 0.5 * eps * g
        for st in range(4):
            un = un + eps * eng_lat.apply_M_power(pn, -1.0)
            (gn,) = torch.autograd.grad(eng_lat.total_action(un).sum(), (un,), create_graph=True)
            pn = pn - (eps if st < 3 else 0.5 * eps) * gn
        return torch.cat([un.reshape(-1), pn.reshape(-1)])

    J = torch.func.jacrev(lf_flat)(torch.cat([u0.reshape(-1), p0.reshape(-1)]))
    sign_j, logdet_j = torch.linalg.slogdet(J)

    eng_fz = w44_mod.RedTTFuzzyNHMCEngine(N=8, Nt=4, kappa=0.10, w0=0.50, parity_sym=True, kinetic_order=4, s2_basis=basis)
    uf0 = eng_fz.apply_M_power(torch.randn((1, 4, eng_fz.K), dtype=torch.float64), -0.5)
    pf0 = eng_fz.apply_M_power(torch.randn_like(uf0), 0.5)
    uf1, pf1 = _leapfrog(eng_fz, uf0, pf0, 0.13, 5)
    uf2, pf2 = _leapfrog(eng_fz, uf1, -pf1, 0.13, 5)
    rev_fz = {
        "u_max_err": float((uf2 - uf0).abs().max().item()),
        "p_max_err": float((-pf2 - pf0).abs().max().item()),
    }

    # 3. Exact unimodular det(exp(kQ)) == 1 and Taylor match of _exact_unimodular_spatial_R_action
    eng_nol = bridge.RedTTHMCEngine(Nt=2, k_max=1, L=6, kappa=0.12, w0=0.50, kinetic_order=0, use_confining_completion=False, include_v4_lich=False)
    u_sm = 0.05 * eng_nol.apply_M_power(torch.randn((1, 2, eng_nol.M, 2, 2), dtype=torch.float64), -0.5)
    Q_sm = eng_nol.unpack_Q(u_sm)
    det_err = float((torch.linalg.det(torch.matrix_exp(0.12 * Q_sm)) - 1.0).abs().max().item())
    co_sm = eng_nol.action_components(u_sm)
    h = 0.02
    r_vals = [float(w44_mod._exact_unimodular_spatial_R_action(sc * Q_sm, 0.12, 6)[0].item()) for sc in (2 * h, h, -h, -2 * h)]
    c2_fd = (-r_vals[0] + 16 * r_vals[1] + 16 * r_vals[2] - r_vals[3]) / (24 * h ** 2)
    c3_fd = (r_vals[0] - 2 * r_vals[1] + 2 * r_vals[2] - r_vals[3]) / (12 * h ** 3)
    c4_fd = (r_vals[0] - 4 * r_vals[1] - 4 * r_vals[2] + r_vals[3]) / (24 * h ** 4)
    unimod_check = {
        "max_abs_det_minus_1": det_err,
        "V2_rel_err": abs(c2_fd - float(co_sm["S_pot_quad"][0])) / abs(float(co_sm["S_pot_quad"][0])),
        "V3_rel_err": abs(c3_fd - 0.12 * float(co_sm["V3_sum"][0])) / abs(0.12 * float(co_sm["V3_sum"][0])),
        "V4_curv_rel_err": abs(c4_fd - (0.12 ** 2) * float(co_sm["V4_sum"][0])) / abs((0.12 ** 2) * float(co_sm["V4_sum"][0])),
    }

    # 4. Audit HMC diagnostics across all 15 Task 1/3 ensembles in JSON
    ens_diag = []
    for e in w44_json["task1_4pt_ensembles"]:
        dg = e["diagnostics"]
        sd_z = (dg["schwinger_dyson_mean"] - 1.0) / max(dg["schwinger_dyson_se"], 1e-15)
        ens_diag.append({
            "label": e["label"],
            "acceptance_rate": dg["acceptance_rate"],
            "creutz_exp_neg_dH": dg["creutz_exp_neg_dH"],
            "schwinger_dyson_mean": dg["schwinger_dyson_mean"],
            "schwinger_dyson_se": dg["schwinger_dyson_se"],
            "schwinger_dyson_z": sd_z,
            "rhat_max": dg.get("action_split_rhat_max", dg.get("action_split_rhat")),
            "tau_int_max": dg.get("tau_int_action_max", dg.get("tau_int_action")),
            "mean_min_regulator_damping": dg["mean_min_regulator_damping"],
            "mean_max_abs_w": dg["mean_max_abs_w"],
            "min_S_over_S_quad": dg["min_S_over_S_quad"],
            "strict_positivity_bound_satisfied": dg["strict_positivity_bound_satisfied"],
        })

    return {
        "finite_diff_gradient_checks": fd_checks,
        "leapfrog_reversibility_lattice": rev_lat,
        "leapfrog_reversibility_fuzzy": rev_fz,
        "leapfrog_jacobian_lattice": {"sign": float(sign_j.item()), "log_abs_det_J": float(logdet_j.item())},
        "unimodular_R_exp_kQ_checks": unimod_check,
        "task1_ensemble_hmc_diagnostics": ens_diag,
        "max_sd_z": max(abs(x["schwinger_dyson_z"]) for x in ens_diag),
        "creutz_range": [min(x["creutz_exp_neg_dH"] for x in ens_diag), max(x["creutz_exp_neg_dH"] for x in ens_diag)],
        "rhat_max_all": max(x["rhat_max"] for x in ens_diag),
        "tau_int_max_all": max(x["tau_int_max"] for x in ens_diag),
    }


# =============================================================================
# Pillar 2: 4-Pt Wick, Gauss-Hermite 1-Loop Check, Exact Full-Lattice PT & Merge
# =============================================================================
def _verify_2d_gauss_hermite_1loop() -> dict[str, Any]:
    """Independent 35-pt 2D Gauss-Hermite verification of all 6 1-loop 4-pt
    topologies (D1_T6_tad, D2_S4_fish, D3_S4S3S3_tri, D4_S3_box, D5_int_Sigma, D5_vtx_1loop)."""
    rng = np.random.default_rng(2026)
    mx, my = 1.7, 2.3
    Dx, Dy = 1.0 / mx, 1.0 / my
    D = np.array([Dx, Dy], dtype=np.float64)

    V3 = np.zeros((2, 2, 2), dtype=np.float64)
    a_v3 = 0.8
    V3[0, 0, 1] = V3[0, 1, 0] = V3[1, 0, 0] = a_v3
    V3[1, 1, 1] = -a_v3 * Dx / Dy  # Enforce exact zero 1-leg tadpole

    A4 = rng.normal(size=(2, 2, 2, 2))
    V4 = sum(np.transpose(A4, p) for p in itertools.permutations(range(4))) / 24.0
    A6 = rng.normal(size=(2, 2, 2, 2, 2, 2))
    T6 = np.zeros((2, 2, 2, 2, 2, 2), dtype=np.float64)
    for p in itertools.permutations(range(6)):
        T6 += np.transpose(A6, p)
    T6 /= 720.0

    d1 = 0.5 * float(np.sum(T6[0, 0, 0, 0] * np.diag(D)))
    d2 = 3.0 * (-0.5) * float(np.sum((V4[0, 0] ** 2) * np.outer(D, D)))
    d3 = 6.0 * float(np.einsum("lr,l,m,r,lm,mr->", V4[0, 0], D, D, D, V3[0], V3[0]))
    MD = V3[0] * D[None, :]
    d4 = -3.0 * float(np.trace(MD @ MD @ MD @ MD))
    Sig2 = np.zeros((2, 2), dtype=np.float64)
    for a in range(2):
        for b in range(2):
            Sig2[a, b] = 0.5 * float(np.sum(np.diag(V4[a, b]) * D)) - 0.5 * float(np.sum(V3[a] * V3[b] * np.outer(D, D)))
    d5_int = 3.0 * float((V3[0, 0] * D) @ Sig2 @ (D * V3[0, 0]))
    gam3 = np.zeros(2, dtype=np.float64)
    for I in range(2):
        g_v4v3 = -0.5 * (
            float(np.sum(V4[0, 0] * V3[I] * np.outer(D, D)))
            + 2.0 * float(np.sum(V4[0, I] * V3[0] * np.outer(D, D)))
        )
        g_tri = float(np.trace((V3[0] * D[None, :]) @ (V3[0] * D[None, :]) @ (V3[I] * D[None, :])))
        gam3[I] = g_v4v3 + g_tri
    d5_vtx = 3.0 * (-2.0) * float(np.sum(gam3 * D * V3[0, 0]))

    gam_tree = float(V4[0, 0, 0, 0] - 3.0 * np.sum((V3[0, 0] ** 2) * D))
    gam_1loop = d1 + d2 + d3 + d4 + d5_int + d5_vtx

    pts, wts = np.polynomial.hermite.hermgauss(35)
    X, Y = np.meshgrid(math.sqrt(2.0 * Dx) * pts, math.sqrt(2.0 * Dy) * pts, indexing="ij")
    W2 = np.outer(wts, wts) / math.pi
    XY = np.stack([X, Y], axis=-1)
    S3_g = np.einsum("ijk,abi,abj,abk->ab", V3, XY, XY, XY) / 6.0
    S4_g = np.einsum("ijkl,abi,abj,abk,abl->ab", V4, XY, XY, XY, XY) / 24.0
    T6_g = np.einsum("ijklmn,abi,abj,abk,abl,abm,abn->ab", T6, XY, XY, XY, XY, XY, XY) / 720.0

    def _gh_gam4(kap: float) -> float:
        wt = W2 * np.exp(-(kap * S3_g + (kap ** 2) * S4_g + (kap ** 4) * T6_g))
        Z = float(np.sum(wt))
        dx = X - float(np.sum(wt * X)) / Z
        dy = Y - float(np.sum(wt * Y)) / Z
        G2 = np.array([
            [float(np.sum(wt * dx * dx)) / Z, float(np.sum(wt * dx * dy)) / Z],
            [float(np.sum(wt * dx * dy)) / Z, float(np.sum(wt * dy * dy)) / Z],
        ])
        dXY = np.stack([dx, dy], axis=-1)
        M4 = np.einsum("ab,abi,abj,abk,abl->ijkl", wt, dXY, dXY, dXY, dXY) / Z
        Wick = np.einsum("ij,kl->ijkl", G2, G2) + np.einsum("ik,jl->ijkl", G2, G2) + np.einsum("il,jk->ijkl", G2, G2)
        G2_inv = np.linalg.inv(G2)
        Gam4 = -np.einsum("ai,bj,ck,dl,ijkl->abcd", G2_inv, G2_inv, G2_inv, G2_inv, M4 - Wick)
        return float(Gam4[0, 0, 0, 0])

    k1, k2 = 0.003, 0.006
    g1, g2 = _gh_gam4(k1) / (k1 ** 2), _gh_gam4(k2) / (k2 ** 2)
    gh_tree = (k2 ** 2 * g1 - k1 ** 2 * g2) / (k2 ** 2 - k1 ** 2)
    gh_1loop = (g2 - g1) / (k2 ** 2 - k1 ** 2)
    return {
        "diag_tree": gam_tree,
        "gh_tree": gh_tree,
        "tree_abs_err": abs(gh_tree - gam_tree),
        "diag_1loop": gam_1loop,
        "gh_1loop": gh_1loop,
        "oneloop_rel_err": abs(gh_1loop - gam_1loop) / max(1e-12, abs(gam_1loop)),
        "by_diagram": {"D1_T6_tad": d1, "D2_S4_fish": d2, "D3_S4S3S3_tri": d3, "D4_S3_box": d4, "D5_int_Sigma": d5_int, "D5_vtx_1loop": d5_vtx},
    }


def compute_exact_full_lattice_pt(
    w44_mod,
    Nt: int,
    L: int,
    include_piece1_1loop: bool = True,
) -> dict[str, Any]:
    """Exact finite-lattice tree-level and 1-loop O(kappa^4) slopes for full-lattice
    quartic observables (W_tree, O_V3ex, V4_curv, V4_lich, T4_kin, S4_tot)."""
    t0 = time.monotonic()
    pt = w44_mod.Lattice4PtPerturbationTheory(Nt=Nt, k_max=1, L=L)
    N_c, M2 = pt.N_c, 2 * pt.M
    all_s4 = np.concatenate([pt.nonpair_spatial, pt.paired_spatial], axis=0)
    p_c = np.array(list(itertools.product(range(2), repeat=4)), dtype=np.int64)
    X4_all = (2 * all_s4[:, None, :] + p_c[None, :, :]).reshape(-1, 4)

    # Spatial O_h Gram-matrix orbits
    orbits: dict[tuple[int, ...], list[int]] = {}
    for idx, (s1, s2, s3, s4) in enumerate(all_s4):
        ks = [pt.k_int[2 * s] for s in (s1, s2, s3, s4)]
        gram = tuple(int(np.dot(ks[i], ks[j])) for i in range(4) for j in range(i, 4))
        orbits.setdefault(gram, []).append(idx)
    rep_idx = np.array([v[0] for v in orbits.values()], dtype=np.int64)
    mult_orb = np.array([len(v) for v in orbits.values()], dtype=np.float64)
    rep_s4 = all_s4[rep_idx]
    n_orb = len(rep_s4)

    # Fast exact tree-level + Piece II external-leg dressing across all Nt^3 kt triples
    X4_rep = (2 * rep_s4[:, None, :] + p_c[None, :, :]).reshape(-1, 4)
    v4c_s, v4l_s = pt.eval_V4_spatial_batch(X4_rep)
    v4c_s = (v4c_s / float(Nt)).reshape(n_orb, 16)
    v4l_s = (v4l_s / float(Nt)).reshape(n_orb, 16)
    V3_bar = pt.V3_sp[:, :, pt.bar_X]
    v3_ch, q2_ch = [], []
    for (i0, i1), (i2, i3) in [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]:
        sa, sb, sc, sd = X4_rep[:, i0], X4_rep[:, i1], X4_rep[:, i2], X4_rep[:, i3]
        q2 = ((pt.k_X[sa] + pt.k_X[sb]) ** 2).sum(axis=-1)
        vv = np.sum(pt.V3_sp[sa, sb] * V3_bar[sc, sd], axis=-1) / float(Nt)
        v3_ch.append(vv.reshape(n_orb, 16))
        q2_ch.append(q2.reshape(n_orb, 16))

    kt_arr = np.array([(a, b, c, (-a - b - c) % Nt) for a in range(Nt) for b in range(Nt) for c in range(Nt)], dtype=np.int64)
    perms4 = list(itertools.permutations(range(4)))
    C_perm = np.zeros((24, n_orb, 16), dtype=np.complex128)
    for pi, (p0, p1, p2, p3) in enumerate(perms4):
        sa, sb, sc, sd = X4_rep[:, p0], X4_rep[:, p1], X4_rep[:, p2], X4_rep[:, p3]
        C_perm[pi] = np.einsum("xij,xij->x", pt.comm_E[sa, sb], pt.comm_E[sc, sd]).reshape(n_orb, 16) / (24.0 * float(Nt))
    w_kt = 2.0 * math.pi * kt_arr / float(Nt)
    qb_kt = 0.5 * (np.exp(1j * w_kt) + 1.0)
    dq_kt = np.exp(1j * w_kt) - 1.0
    F_perm = np.stack([qb_kt[:, p0] * dq_kt[:, p1] * qb_kt[:, p2] * dq_kt[:, p3] for p0, p1, p2, p3 in perms4], axis=1)
    T4_all = np.einsum("kp,poq->koq", F_perm, C_perm)

    D4 = pt.D_4d[:, 0::2]
    D_prod = (
        D4[kt_arr[:, 0:1], rep_s4[None, :, 0]]
        * D4[kt_arr[:, 1:2], rep_s4[None, :, 1]]
        * D4[kt_arr[:, 2:3], rep_s4[None, :, 2]]
        * D4[kt_arr[:, 3:4], rep_s4[None, :, 3]]
    )
    V3ex_all = np.zeros((len(kt_arr), n_orb, 16), dtype=np.complex128)
    for ch_i, ((i0, i1), _) in enumerate([((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]):
        q_kt = (kt_arr[:, i0] + kt_arr[:, i1]) % Nt
        q2 = q2_ch[ch_i]
        m_nz = q2 > 0.5
        D_int = np.zeros((len(kt_arr), n_orb, 16), dtype=np.float64)
        D_int[:, m_nz] = 1.0 / (pt.kt2[q_kt[:, None]] + q2[None, m_nz])
        V3ex_all += D_int * v3_ch[ch_i][None, :, :]
    S4_all = v4c_s[None, :, :] + v4l_s[None, :, :] + T4_all
    Gam_tree = S4_all - V3ex_all
    wt = (D_prod * mult_orb[None, :])[:, :, None] / 24.0

    tree_exact = {}
    for name, W_arr in [
        ("V4_curv", v4c_s[None]),
        ("V4_lich", v4l_s[None]),
        ("T4_kin", T4_all),
        ("S4_tot", S4_all),
        ("O_V3ex", V3ex_all),
        ("W_tree", Gam_tree),
    ]:
        tree_exact[name] = float(np.real(np.sum(wt * W_arr * Gam_tree.conj())))

    # Piece II: external-leg self-energy dressing -4 D Sigma_2
    Sig = pt.Sigma_2
    G_4 = Gam_tree.reshape(len(kt_arr), n_orb, 2, 2, 2, 2)
    leg0_M = -D4[kt_arr[:, 0:1], rep_s4[None, :, 0]][:, :, None, None] * Sig[kt_arr[:, 0:1], rep_s4[None, :, 0]]
    leg1_M = -D4[kt_arr[:, 1:2], rep_s4[None, :, 1]][:, :, None, None] * Sig[kt_arr[:, 1:2], rep_s4[None, :, 1]]
    leg2_M = -D4[kt_arr[:, 2:3], rep_s4[None, :, 2]][:, :, None, None] * Sig[kt_arr[:, 2:3], rep_s4[None, :, 2]]
    leg3_M = -D4[kt_arr[:, 3:4], rep_s4[None, :, 3]][:, :, None, None] * Sig[kt_arr[:, 3:4], rep_s4[None, :, 3]]
    dG_Gam = (
        np.einsum("abip,abpjkl->abijkl", leg0_M, G_4)
        + np.einsum("abjq,abiqkl->abijkl", leg1_M, G_4)
        + np.einsum("abkr,abijrl->abijkl", leg2_M, G_4)
        + np.einsum("abls,abijks->abijkl", leg3_M, G_4)
    ).reshape(len(kt_arr), n_orb, 16)
    piece2_W = float(np.real(np.sum(wt * Gam_tree * dG_Gam.conj())))
    piece2_V3 = float(np.real(np.sum(wt * V3ex_all * dG_Gam.conj())))

    out: dict[str, Any] = {
        "Nt": Nt,
        "L": L,
        "n_spatial_orbits": n_orb,
        "tree_exact": tree_exact,
        "piece2_ext_leg_slope": {"W_tree": piece2_W, "O_V3ex": piece2_V3},
    }

    if include_piece1_1loop:
        v4c_all, v4l_all = pt.eval_V4_spatial_batch(X4_all)
        V4_sp = np.zeros((N_c, N_c, N_c, N_c), dtype=np.complex128)
        V4_sp[X4_all[:, 0], X4_all[:, 1], X4_all[:, 2], X4_all[:, 3]] = v4c_all + v4l_all
        comm_f = pt.comm_E.reshape(N_c, N_c, 9)
        kt_all = np.arange(Nt, dtype=np.int64)
        w_1d = 2.0 * math.pi * kt_all / float(Nt)
        qb_1d = 0.5 * (np.exp(1j * w_1d) + 1.0)
        dq_1d = np.exp(1j * w_1d) - 1.0
        V3_M = pt.V3_sp[:, :, pt.bar_X]

        sp_pairs_arr: dict[tuple[int, int, int], tuple[np.ndarray, np.ndarray]] = {}
        tmp_sp: dict[tuple[int, int, int], list[tuple[int, int]]] = {}
        for xl in range(N_c):
            for xr in range(N_c):
                qv = tuple(int(v) for v in (pt.k_int[xl] + pt.k_int[xr]))
                tmp_sp.setdefault(qv, []).append((xl, xr))
        for qv, pairs in tmp_sp.items():
            sp_pairs_arr[qv] = (np.array([p[0] for p in pairs], dtype=np.int64), np.array([p[1] for p in pairs], dtype=np.int64))

        def _fast_v4(kt4: np.ndarray, X4: np.ndarray) -> np.ndarray:
            v = V4_sp[X4[:, 0], X4[:, 1], X4[:, 2], X4[:, 3]].copy()
            if np.any(kt4 != 0):
                t4 = np.zeros(len(X4), dtype=np.complex128)
                for (i0, i1), (i2, i3) in [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]:
                    f01 = qb_1d[kt4[:, i0]] * dq_1d[kt4[:, i1]] - dq_1d[kt4[:, i0]] * qb_1d[kt4[:, i1]]
                    f23 = qb_1d[kt4[:, i2]] * dq_1d[kt4[:, i3]] - dq_1d[kt4[:, i2]] * qb_1d[kt4[:, i3]]
                    cf = np.sum(comm_f[X4[:, i0], X4[:, i1]] * comm_f[X4[:, i2], X4[:, i3]], axis=-1)
                    t4 += (2.0 * f01 * f23) * cf
                v += t4 / 24.0
            return v

        tri_cache: dict[tuple[int, int], Any] = {}
        for sc in range(M2):
            kc_v = pt.k_int[2 * sc]
            for sd in range(M2):
                kcd_v = kc_v + pt.k_int[2 * sd]
                qv_cd = (int(kcd_v[0]), int(kcd_v[1]), int(kcd_v[2]))
                if qv_cd not in sp_pairs_arr:
                    tri_cache[(sc, sd)] = None
                    continue
                xlp_a, xr_a = sp_pairs_arr[qv_cd]
                xl_a = pt.bar_X[xlp_a]
                v3_sum_list, xm_rep_list, idx_keep = [], [], []
                for ii, (xl, xr) in enumerate(zip(xl_a, xr_a)):
                    km = (int(kc_v[0] + pt.k_int[xl, 0]), int(kc_v[1] + pt.k_int[xl, 1]), int(kc_v[2] + pt.k_int[xl, 2]))
                    if km not in pt.k_to_X:
                        continue
                    xm_arr = np.array(pt.k_to_X[km], dtype=np.int64)
                    v3_sum_sp = np.einsum("pm,qm->pq", pt.V3_sp[2 * sc : 2 * sc + 2, xl, pt.bar_X[xm_arr]], pt.V3_sp[2 * sd : 2 * sd + 2, xm_arr, pt.bar_X[xr]])
                    if np.max(np.abs(v3_sum_sp)) < 1e-14:
                        continue
                    idx_keep.append(ii)
                    v3_sum_list.append(v3_sum_sp)
                    xm_rep_list.append(xm_arr[0])
                if not idx_keep:
                    tri_cache[(sc, sd)] = None
                else:
                    tri_cache[(sc, sd)] = (qv_cd, np.array(idx_keep, dtype=np.int64), xl_a[idx_keep], np.array(xm_rep_list, dtype=np.int64), xr_a[idx_keep], np.stack(v3_sum_list, axis=-1))

        v4_pair_cache: dict[tuple, Any] = {}
        def _get_v4_pair(kA: int, sA: int, kB: int, sB: int, q_kt: int, qv: tuple[int, int, int], conj_LR: bool):
            key = (int(kA), int(sA), int(kB), int(sB), int(q_kt), qv, conj_LR)
            if key in v4_pair_cache:
                return v4_pair_cache[key]
            if qv not in sp_pairs_arr:
                v4_pair_cache[key] = None
                return None
            xl_a, xr_a = sp_pairs_arr[qv]
            kt_L = np.repeat(kt_all, len(xl_a))
            kt_R = (q_kt - kt_L) % Nt
            XL, XR = np.tile(xl_a, Nt), np.tile(xr_a, Nt)
            if conj_LR:
                ktL_u, XL_u, ktR_u, XR_u = (-kt_L) % Nt, pt.bar_X[XL], (-kt_R) % Nt, pt.bar_X[XR]
            else:
                ktL_u, XL_u, ktR_u, XR_u = kt_L, XL, kt_R, XR
            n_lp = len(kt_L)
            kt4 = np.tile(np.column_stack([np.full(n_lp, kA), np.full(n_lp, kB), ktL_u, ktR_u]), (4, 1))
            X4 = np.concatenate([
                np.column_stack([np.full(n_lp, 2 * sA + pa), np.full(n_lp, 2 * sB + pb), XL_u, XR_u])
                for pa in (0, 1) for pb in (0, 1)
            ], axis=0)
            res = _fast_v4(kt4, X4).reshape(2, 2, Nt, len(xl_a))
            v4_pair_cache[key] = res
            return res

        gam3_cache: dict[tuple, Any] = {}
        def _get_gam3(kA: int, sA: int, kB: int, sB: int):
            key = (int(kA), int(sA), int(kB), int(sB))
            if key in gam3_cache:
                return gam3_cache[key]
            qv = tuple(int(v) for v in (pt.k_int[2 * sA] + pt.k_int[2 * sB]))
            if qv not in pt.k_to_X:
                gam3_cache[key] = None
                return None
            q_kt = (kA + kB) % Nt
            I_arr = np.array(pt.k_to_X[qv], dtype=np.int64)
            I_bar_arr = pt.bar_X[I_arr]
            q_kt_bar = (-q_kt) % Nt
            out_g3 = np.zeros((2, 2, len(I_arr)), dtype=np.complex128)
            v4_0 = _get_v4_pair(kA, sA, kB, sB, q_kt, qv, conj_LR=True)
            if v4_0 is not None:
                xl_a, xr_a = sp_pairs_arr[qv]
                kt_L = np.repeat(kt_all, len(xl_a))
                kt_R = (q_kt - kt_L) % Nt
                XL, XR = np.tile(xl_a, Nt), np.tile(xr_a, Nt)
                dLR = pt.D_4d[kt_L, XL] * pt.D_4d[kt_R, XR]
                v3_0 = pt.V3_sp[I_bar_arr[:, None], XL[None, :], XR[None, :]]
                out_g3 += -0.5 * np.einsum("abn,n,in->abi", v4_0.reshape(2, 2, -1), dLR, v3_0) / float(Nt * math.sqrt(Nt))
            for k_keep, s_keep, k_other, s_other, transpose_ab in [(kA, sA, kB, sB, False), (kB, sB, kA, sA, True)]:
                qv_o = tuple(int(v) for v in -pt.k_int[2 * s_other])
                if qv_o in sp_pairs_arr:
                    xl_a, xr_a = sp_pairs_arr[qv_o]
                    kt_L = np.repeat(kt_all, len(xl_a))
                    kt_R = ((-k_other) % Nt - kt_L) % Nt
                    XL, XR = np.tile(xl_a, Nt), np.tile(xr_a, Nt)
                    dLR = pt.D_4d[kt_L, XL] * pt.D_4d[kt_R, XR]
                    n_lp = len(kt_L)
                    kt4_b = np.tile(np.column_stack([np.full(n_lp, k_keep), np.full(n_lp, q_kt_bar), (-kt_L) % Nt, (-kt_R) % Nt]), (4, 1))
                    X4_b = np.concatenate([
                        np.column_stack([np.full(n_lp, 2 * s_keep + pk), np.full(n_lp, Ib), pt.bar_X[XL], pt.bar_X[XR]])
                        for pk in (0, 1) for Ib in I_bar_arr
                    ], axis=0)
                    v4_1 = _fast_v4(kt4_b, X4_b).reshape(2, len(I_arr), n_lp)
                    v3_1 = pt.V3_sp[2 * s_other : 2 * s_other + 2, XL, XR]
                    term = -0.5 * np.einsum("ain,n,bn->abi", v4_1, dLR, v3_1) / float(Nt * math.sqrt(Nt))
                    out_g3 += term.transpose(1, 0, 2) if transpose_ab else term
            Ma, Mb, Mc = V3_M[2 * sA : 2 * sA + 2], V3_M[2 * sB : 2 * sB + 2], V3_M[I_bar_arr]
            kt2_a = (kA + kt_all) % Nt
            kt3_a = (kB + kt2_a) % Nt
            Ta = Ma[None, :, :, :] * pt.D_4d[kt2_a][:, None, None, :]
            Tb = Mb[None, :, :, :] * pt.D_4d[kt3_a][:, None, None, :]
            Tc = Mc[None, :, :, :] * pt.D_4d[kt_all][:, None, None, :]
            Pab = np.matmul(Ta[:, :, None], Tb[:, None, :])
            out_g3 += np.einsum("tabij,tcji->abc", Pab, Tc) / float(Nt * math.sqrt(Nt))
            gam3_cache[key] = out_g3
            return out_g3

        kt_tr: dict[tuple[int, int, int, int], int] = {}
        for a in range(Nt):
            for b in range(a, Nt):
                for c in range(b, Nt):
                    d = (-a - b - c) % Nt
                    if d >= c:
                        ms = (a, b, c, d)
                        canon = min(ms, tuple(sorted((-x) % Nt for x in ms)))
                        kt_tr[canon] = kt_tr.get(canon, 0) + len(set(itertools.permutations(ms)))

        p1_W = {k: 0.0 for k in ("D1_T6_tad", "D2_S4_fish", "D3_S4S3S3_tri", "D4_S3_box", "D5_int_Sigma", "D5_vtx_1loop")}
        p1_V3 = {k: 0.0 for k in p1_W}
        for kt_ext, m_kt_int in kt_tr.items():
            m_kt = float(m_kt_int)
            kt4_b = np.broadcast_to(np.array(kt_ext, dtype=np.int64)[None, :], (n_orb * 16, 4))
            d1_all = (pt._eval_t6_tad_vertex_batch(kt4_b, X4_rep) / float(Nt)).reshape(n_orb, 2, 2, 2, 2)
            s4_all = (_fast_v4(kt4_b, X4_rep) / float(Nt)).reshape(n_orb, 2, 2, 2, 2)
            v3e_all = pt.eval_V3_exch_batch(kt4_b, X4_rep).reshape(n_orb, 2, 2, 2, 2)
            w_all = s4_all - v3e_all

            for oi, s_ext in enumerate(rep_s4):
                w_q = m_kt * mult_orb[oi] * float(D4[kt_ext[0], s_ext[0]] * D4[kt_ext[1], s_ext[1]] * D4[kt_ext[2], s_ext[2]] * D4[kt_ext[3], s_ext[3]]) / 24.0
                W_t, V3_t = w_all[oi], v3e_all[oi]

                d2 = np.zeros((2, 2, 2, 2), dtype=np.complex128)
                for (i0, i1), (i2, i3) in [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]:
                    qv = tuple(int(v) for v in (pt.k_int[2 * s_ext[i0]] + pt.k_int[2 * s_ext[i1]]))
                    q_kt = (kt_ext[i0] + kt_ext[i1]) % Nt
                    vA = _get_v4_pair(kt_ext[i0], s_ext[i0], kt_ext[i1], s_ext[i1], q_kt, qv, conj_LR=True)
                    if vA is None:
                        continue
                    vB = _get_v4_pair(kt_ext[i2], s_ext[i2], kt_ext[i3], s_ext[i3], q_kt, qv, conj_LR=False)
                    xl_a, xr_a = sp_pairs_arr[qv]
                    kt_R = (q_kt - kt_all) % Nt
                    dLR = pt.D_4d[kt_all[:, None], xl_a[None, :]] * pt.D_4d[kt_R[:, None], xr_a[None, :]]
                    d2 += (-0.5 * np.einsum("abtn,tn,cdtn->abcd", vA, dLR, vB) / float(Nt * Nt)).transpose(*np.argsort([i0, i1, i2, i3]))

                d3 = np.zeros((2, 2, 2, 2), dtype=np.complex128)
                for ia, ib, ic, id_ in [(0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2), (1, 2, 0, 3), (1, 3, 0, 2), (2, 3, 0, 1)]:
                    tc = tri_cache[(int(s_ext[ic]), int(s_ext[id_]))]
                    if tc is None:
                        continue
                    qv_cd, idx_keep, xl_k, xm_k, xr_k, v3_sp_k = tc
                    q_kt_cd = (kt_ext[ic] + kt_ext[id_]) % Nt
                    v4_ab = _get_v4_pair(kt_ext[ia], s_ext[ia], kt_ext[ib], s_ext[ib], q_kt_cd, qv_cd, conj_LR=False)
                    v4_k = v4_ab[:, :, :, idx_keep]
                    kt_L = (-kt_all) % Nt
                    kt_M = (kt_ext[ic] + kt_L) % Nt
                    kt_R = (kt_ext[id_] + kt_M) % Nt
                    dLMR = pt.D_4d[kt_L[:, None], xl_k[None, :]] * pt.D_4d[kt_M[:, None], xm_k[None, :]] * pt.D_4d[kt_R[:, None], xr_k[None, :]]
                    d3 += (np.einsum("abtn,tn,cdn->abcd", v4_k, dLMR, v3_sp_k) / float(Nt * Nt)).transpose(*np.argsort([ia, ib, ic, id_]))

                d4 = np.zeros((2, 2, 2, 2), dtype=np.complex128)
                M_by_leg = [V3_M[2 * s_ext[leg] : 2 * s_ext[leg] + 2] for leg in range(4)]
                for ia, ib, ic, id_ in [(0, 1, 2, 3), (0, 1, 3, 2), (0, 2, 1, 3)]:
                    kt2_a = (kt_ext[ia] + kt_all) % Nt
                    kt3_a = (kt_ext[ib] + kt2_a) % Nt
                    kt4_a = (kt_ext[ic] + kt3_a) % Nt
                    Ta = M_by_leg[ia][None, :, :, :] * pt.D_4d[kt2_a][:, None, None, :]
                    Tb = M_by_leg[ib][None, :, :, :] * pt.D_4d[kt3_a][:, None, None, :]
                    Tc = M_by_leg[ic][None, :, :, :] * pt.D_4d[kt4_a][:, None, None, :]
                    Td = M_by_leg[id_][None, :, :, :] * pt.D_4d[kt_all][:, None, None, :]
                    Pab = np.matmul(Ta[:, :, None], Tb[:, None, :])
                    Pcd = np.matmul(Tc[:, :, None], Td[:, None, :])
                    d4 += (-np.einsum("tabij,tcdji->abcd", Pab, Pcd) / float(Nt * Nt)).transpose(*np.argsort([ia, ib, ic, id_]))

                d5_i = np.zeros((2, 2, 2, 2), dtype=np.complex128)
                d5_v = np.zeros((2, 2, 2, 2), dtype=np.complex128)
                for (i0, i1), (i2, i3) in [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]:
                    qv = tuple(int(v) for v in (pt.k_int[2 * s_ext[i0]] + pt.k_int[2 * s_ext[i1]]))
                    if qv not in pt.k_to_X:
                        continue
                    q_kt = (kt_ext[i0] + kt_ext[i1]) % Nt
                    I_list = pt.k_to_X[qv]
                    I_bar_list = [int(pt.bar_X[ii]) for ii in I_list]
                    Sig_2x2 = Sig[q_kt, I_list[0] // 2]
                    vL = pt.V3_sp[2 * s_ext[i0] : 2 * s_ext[i0] + 2, 2 * s_ext[i1] : 2 * s_ext[i1] + 2, :][:, :, I_bar_list]
                    vR = pt.V3_sp[2 * s_ext[i2] : 2 * s_ext[i2] + 2, 2 * s_ext[i3] : 2 * s_ext[i3] + 2, :][:, :, I_list]
                    D_q = pt.D_4d[q_kt, I_list[0]]
                    inv_p = np.argsort([i0, i1, i2, i3])
                    d5_i += (np.einsum("abi,ij,cdj->abcd", vL, Sig_2x2, vR) * (D_q * D_q) / float(Nt)).transpose(*inv_p)
                    g3_L = _get_gam3(kt_ext[i0], s_ext[i0], kt_ext[i1], s_ext[i1])
                    g3_R = _get_gam3(kt_ext[i2], s_ext[i2], kt_ext[i3], s_ext[i3])
                    d5_v += (-(np.einsum("abi,cdi->abcd", g3_L, vR) + np.einsum("abi,cdi->abcd", vL, g3_R)) * D_q / math.sqrt(float(Nt))).transpose(*inv_p)

                for dk, dtens in [
                    ("D1_T6_tad", d1_all[oi]),
                    ("D2_S4_fish", d2),
                    ("D3_S4S3S3_tri", d3),
                    ("D4_S3_box", d4),
                    ("D5_int_Sigma", d5_i),
                    ("D5_vtx_1loop", d5_v),
                ]:
                    p1_W[dk] += w_q * float(np.real(np.sum(W_t * dtens.conj())))
                    p1_V3[dk] += w_q * float(np.real(np.sum(V3_t * dtens.conj())))

        p1_W_tot = sum(p1_W.values())
        p1_V3_tot = sum(p1_V3.values())
        out["piece1_1loop_4pt_slope"] = {
            "W_tree_by_diag": p1_W,
            "W_tree_total": p1_W_tot,
            "O_V3ex_by_diag": p1_V3,
            "O_V3ex_total": p1_V3_tot,
        }
        out["total_1loop_slope"] = {
            "W_tree": p1_W_tot + piece2_W,
            "O_V3ex": p1_V3_tot + piece2_V3,
        }

    out["elapsed_seconds"] = round(time.monotonic() - t0, 4)
    return out


def audit_4pt_wick_replica_and_pt(
    w44_mod,
    w44_json: dict[str, Any],
    full_1loop_L_list: tuple[int, ...] = (6, 8, 10),
) -> dict[str, Any]:
    # 1. Exact 2D Gauss-Hermite check of D1..D5
    gh_check = _verify_2d_gauss_hermite_1loop()

    # 2. Exact 4th-derivative check of O_V3ex == eval_V3_exch_batch + brute-force vs Gram-orbit check on Nt=4, L=6
    pt4 = w44_mod.Lattice4PtPerturbationTheory(Nt=4, k_max=1, L=6)
    bridge = w44_mod.load_bridge()
    eng1 = bridge.RedTTHMCEngine(Nt=4, k_max=1, L=6, kappa=1.0, kinetic_order=1, use_confining_completion=False)

    def _mode_u(Nt: int, M: int, kt: int, m_: int, p: int, r: int) -> torch.Tensor:
        u_out = torch.zeros((1, Nt, M, 2, 2), dtype=torch.float64)
        tau = torch.arange(Nt, dtype=torch.float64)
        ang = 2.0 * math.pi * kt * tau / float(Nt)
        if r == 0:
            u_out[0, :, m_, p, 0] = math.sqrt(2.0 / Nt) * torch.cos(ang)
            u_out[0, :, m_, p, 1] = math.sqrt(2.0 / Nt) * torch.sin(ang)
        else:
            u_out[0, :, m_, p, 0] = -math.sqrt(2.0 / Nt) * torch.sin(ang)
            u_out[0, :, m_, p, 1] = math.sqrt(2.0 / Nt) * torch.cos(ang)
        return u_out

    leg_specs = [(1, 0, 0, False), (0, 1, 0, False), (3, 4, 1, False), (0, 8, 0, True)]
    eps_fd = 0.05
    u_stencil, u_meta = [], []
    for r_tup in itertools.product((0, 1), repeat=4):
        dirs = [_mode_u(4, pt4.M, kt, m_, p, r) for (kt, m_, p, _), r in zip(leg_specs, r_tup)]
        coef = 1.0
        for (_, _, _, is_bar), r in zip(leg_specs, r_tup):
            coef *= (0.5j if is_bar else -0.5j) if r == 1 else 0.5
        for s_tup in itertools.product((1.0, -1.0), repeat=4):
            u_stencil.append((eps_fd * (s_tup[0] * dirs[0] + s_tup[1] * dirs[1] + s_tup[2] * dirs[2] + s_tup[3] * dirs[3]))[0])
            u_meta.append((coef, float(s_tup[0] * s_tup[1] * s_tup[2] * s_tup[3])))
    ch = w44_mod._eval_full_lattice_quartic_channels(eng1, eng1, torch.stack(u_stencil, dim=0))
    fd_v3ex = sum(c * s * float(v) for (c, s), v in zip(u_meta, ch["O_V3ex"])) / (16.0 * eps_fd ** 4)
    kt4_t = np.array([[1, 0, 3, 0]], dtype=np.int64)
    X4_t = np.array([[0, 2, 9, 2 * (8 + pt4.M)]], dtype=np.int64)
    an_v3ex = complex(pt4.eval_V3_exch_batch(kt4_t, X4_t)[0])
    v3ex_4th_deriv_rel_err = abs(fd_v3ex - an_v3ex) / max(1e-12, abs(an_v3ex))

    # Brute force vs Gram orbit at kt=(0,0,0,0)
    all_s4 = np.concatenate([pt4.nonpair_spatial, pt4.paired_spatial], axis=0)
    p_c = np.array(list(itertools.product(range(2), repeat=4)), dtype=np.int64)
    X4_all = (2 * all_s4[:, None, :] + p_c[None, :, :]).reshape(-1, 4)
    v4c_b, v4l_b = pt4.eval_V4_spatial_batch(X4_all)
    v3e_0 = pt4.eval_V3_exch_batch(np.zeros((len(X4_all), 4), dtype=np.int64), X4_all).reshape(len(all_s4), 16)
    gam0 = ((v4c_b + v4l_b) / 4.0).reshape(len(all_s4), 16) - v3e_0
    D0 = pt4.D_4d[0, 0::2]
    Dp0 = D0[all_s4[:, 0]] * D0[all_s4[:, 1]] * D0[all_s4[:, 2]] * D0[all_s4[:, 3]]
    bf_val = float(np.real(np.sum((Dp0[:, None] / 24.0) * gam0 * gam0.conj())))
    orbits = {}
    for idx, (s1, s2, s3, s4) in enumerate(all_s4):
        ks = [pt4.k_int[2 * s] for s in (s1, s2, s3, s4)]
        orbits.setdefault(tuple(int(np.dot(ks[i], ks[j])) for i in range(4) for j in range(i, 4)), []).append(idx)
    rep_idx = np.array([v[0] for v in orbits.values()], dtype=np.int64)
    mult = np.array([len(v) for v in orbits.values()], dtype=np.float64)
    orb_val = float(np.real(np.sum(((Dp0[rep_idx] * mult)[:, None] / 24.0) * gam0[rep_idx] * gam0[rep_idx].conj())))
    orbit_bf_rel_err = abs(bf_val - orb_val) / max(1e-12, abs(bf_val))

    # 3. Exact full-lattice tree + 1-loop PT across L in {6, 8, 10} and Nt=8, L=6
    full_pt_by_L: dict[str, Any] = {}
    for L_v in (6, 8, 10):
        res_pt = compute_exact_full_lattice_pt(w44_mod, Nt=L_v, L=L_v, include_piece1_1loop=(L_v in full_1loop_L_list))
        hmc_full = w44_json["task1_kappa_extrapolation_and_1loop"][str(L_v)]["full_lattice_channel_fits"]
        comp: dict[str, Any] = {}
        for wk in ("W_tree", "O_V3ex", "V4_curv", "V4_lich"):
            tr_ex = res_pt["tree_exact"][wk]
            hmc_i = hmc_full[wk]["kappa_to_0_intercept_fit"]
            hmc_i_se = hmc_full[wk]["kappa_to_0_intercept_se"]
            entry: dict[str, Any] = {
                "exact_tree": tr_ex,
                "hmc_intercept": hmc_i,
                "hmc_intercept_se": hmc_i_se,
                "z_intercept_vs_exact_tree": (hmc_i - tr_ex) / max(hmc_i_se, 1e-15),
            }
            if wk in ("W_tree", "O_V3ex") and "total_1loop_slope" in res_pt:
                sl_ex = res_pt["total_1loop_slope"][wk]
                hmc_s = hmc_full[wk]["O_k4_slope_fit"]
                hmc_s_se = hmc_full[wk]["O_k4_slope_se"]
                entry.update({
                    "exact_1loop_piece1": res_pt["piece1_1loop_4pt_slope"][f"{wk}_total"],
                    "exact_1loop_piece2": res_pt["piece2_ext_leg_slope"][wk],
                    "exact_1loop_slope": sl_ex,
                    "hmc_slope": hmc_s,
                    "hmc_slope_se": hmc_s_se,
                    "z_slope_vs_exact_1loop": (hmc_s - sl_ex) / max(hmc_s_se, 1e-15),
                    "z_slope_nonzero": hmc_full[wk]["z_O_k4_nonzero"],
                })
            comp[wk] = entry
        full_pt_by_L[str(L_v)] = {"pt": res_pt, "comparison_vs_hmc": comp}

    pt_nt8_l6 = compute_exact_full_lattice_pt(w44_mod, Nt=8, L=6, include_piece1_1loop=False)

    # 4. Replica pooling & L=10 split-batch audit + report.md intercept-error range audit
    replica_audit = []
    for e in w44_json["task1_4pt_ensembles"]:
        c = e["config"]
        n_blk = c["n_blocks_total"]
        n_jk_wick = min(n_blk, 32)
        replica_audit.append({
            "label": e["label"],
            "n_replicas": c["n_replicas"],
            "n_chains_total": c["n_chains_total"],
            "n_meas_per_chain": c["n_meas"],
            "n_warmup": c["n_warmup"],
            "n_blocks_per_chain": c["n_blocks_per_chain"],
            "n_blocks_total": n_blk,
            "n_jk_wick": n_jk_wick,
            "divisible_by_32": (n_blk % n_jk_wick == 0),
        })

    # Also test merge_4pt_replicas on two identical-config CPU replicas vs pooled single ensemble
    cur4 = pt4.build_curated_momentum_helicity_channels()
    r1 = w44_mod.run_4pt_and_os_hmc_ensemble(
        Nt=4, k_max=1, L=6, kappa=0.08, w0=0.50,
        n_chains=4, n_warmup=10, n_meas=20, n_steps=4, init_eps=0.14,
        n_blocks_per_chain=1, seed=3101, device="cpu", pt_cache=pt4, curated_cache=cur4, return_blocks=True, verbose=False,
    )
    r2 = w44_mod.run_4pt_and_os_hmc_ensemble(
        Nt=4, k_max=1, L=6, kappa=0.08, w0=0.50,
        n_chains=4, n_warmup=10, n_meas=20, n_steps=4, init_eps=0.14,
        n_blocks_per_chain=1, seed=3102, device="cpu", pt_cache=pt4, curated_cache=cur4, return_blocks=True, verbose=False,
    )
    merged = w44_mod.merge_4pt_replicas("cpu_merge_test", [r1, r2], pt4, cur4)
    mean_g0_sep = 0.5 * (r1["two_point"]["all_mode_G0_mean"] + r2["two_point"]["all_mode_G0_mean"])
    merge_g0_diff = abs(merged["two_point"]["all_mode_G0_mean"] - mean_g0_sep)

    # Check report.md intercept rel_diff claims across L=6,8,10
    static_rel_diffs = {
        str(L_v): w44_json["task1_kappa_extrapolation_and_1loop"][str(L_v)]["explicit_channel_fits"]["nonpair_static_all"]["rel_diff_intercept_vs_exact_tree"]
        for L_v in (6, 8, 10)
    }
    dynamic_rel_diffs = {
        str(L_v): w44_json["task1_kappa_extrapolation_and_1loop"][str(L_v)]["explicit_channel_fits"]["nonpair_dynamic_all"]["rel_diff_intercept_vs_exact_tree"]
        for L_v in (6, 8, 10)
    }

    return {
        "gauss_hermite_2d_1loop_check": gh_check,
        "v3ex_4th_deriv_rel_err": v3ex_4th_deriv_rel_err,
        "orbit_vs_bruteforce_rel_err": orbit_bf_rel_err,
        "full_lattice_pt_by_L": full_pt_by_L,
        "full_lattice_tree_Nt8_L6": pt_nt8_l6["tree_exact"],
        "replica_merge_audit": replica_audit,
        "cpu_merge_g0_exact_avg_diff": merge_g0_diff,
        "curated_intercept_rel_diffs": {
            "nonpair_static_all": static_rel_diffs,
            "nonpair_dynamic_all": dynamic_rel_diffs,
            "report_md_static_claim_upper_bound": 0.087,
            "actual_static_max_rel_diff_at_L10": static_rel_diffs["10"],
        },
    }


# =============================================================================
# Pillar 3: w0 -> 0^+ Phase Diagram, Curved-Kinetic Floor & w0=0 Instability
# =============================================================================
def audit_w0_phase_diagram_and_instability(w44_mod, w44_json: dict[str, Any]) -> dict[str, Any]:
    pt_t2 = w44_mod.Lattice4PtPerturbationTheory(Nt=8, k_max=1, L=6)
    G0_free = float(pt_t2.oneloop_2pt["all_mode_G0_free"])
    ol_comp = pt_t2.oneloop_2pt["all_mode_dG0_over_k2_by_component"]
    kin_tad_1loop = float(ol_comp["kin_tadpole"])

    # 1. Re-verify plateau chi2/dof and w0=0.001 asymptotic comparison to kin_tadpole
    t2_audit: dict[str, Any] = {}
    for k_str, kd in w44_json["task2_w0_phase_diagram"].items():
        rows = kd["w0_rows"]
        plat = [r for r in rows if r["mean_min_damp"] >= 0.95]
        vals_2 = np.array([r["dG0_over_k2"] for r in plat])
        ses_2 = np.array([r["dG0_over_k2_se"] for r in plat])
        w2 = 1.0 / (ses_2 ** 2)
        mu2 = float(np.sum(w2 * vals_2) / np.sum(w2))
        chi2_2 = float(np.sum(w2 * (vals_2 - mu2) ** 2))
        vals_4 = np.array([r["W_tree_gamma4_over_k2"] for r in plat])
        ses_4 = np.array([r["W_tree_gamma4_over_k2_se"] for r in plat])
        w4 = 1.0 / (ses_4 ** 2)
        mu4 = float(np.sum(w4 * vals_4) / np.sum(w4))
        chi2_4 = float(np.sum(w4 * (vals_4 - mu4) ** 2))

        row_001 = next(r for r in rows if abs(r["w0"] - 0.001) < 1e-9)
        row_050 = next(r for r in rows if abs(r["w0"] - 0.50) < 1e-9)
        row_080 = next(r for r in rows if abs(r["w0"] - 0.80) < 1e-9)
        t2_audit[k_str] = {
            "recomputed_2pt_chi2": chi2_2,
            "recomputed_4pt_chi2": chi2_4,
            "dof": len(plat) - 1,
            "w0_0001_dG0_over_k2": row_001["dG0_over_k2"],
            "w0_0001_dG0_over_k2_se": row_001["dG0_over_k2_se"],
            "z_w0_0001_dG_vs_zero": row_001["dG0_over_k2"] / row_001["dG0_over_k2_se"],
            "z_w0_0001_dG_vs_kin_tadpole": (row_001["dG0_over_k2"] - kin_tad_1loop) / row_001["dG0_over_k2_se"],
            "w0_0001_W_tree_over_k2": row_001["W_tree_gamma4_over_k2"],
            "w0_0001_W_tree_over_k2_se": row_001["W_tree_gamma4_over_k2_se"],
            "w0_0001_min_S_over_S_quad": row_001["min_S_over_S_quad"],
            "w0_050_vs_080_W_z": (row_050["W_tree_gamma4_over_k2"] - row_080["W_tree_gamma4_over_k2"]) / math.sqrt(row_050["W_tree_gamma4_over_k2_se"] ** 2 + row_080["W_tree_gamma4_over_k2_se"] ** 2),
            "w0_050_min_damp": row_050["mean_min_damp"],
            "w0_080_min_damp": row_080["mean_min_damp"],
        }

    # 2. CPU spot test at kappa=0.18, w0=0.001 (init_eps=0.05 vs 0.12) + pure S_kin + S_pot_quad HMC
    r_eps05 = w44_mod.run_4pt_and_os_hmc_ensemble(
        Nt=8, k_max=1, L=6, kappa=0.18, w0=0.001,
        n_chains=16, n_warmup=60, n_meas=80, n_steps=8, init_eps=0.05,
        n_blocks_per_chain=1, seed=8180, device="cpu", pt_cache=pt_t2, measure_explicit_4pt=False, verbose=False,
    )
    r_eps12 = w44_mod.run_4pt_and_os_hmc_ensemble(
        Nt=8, k_max=1, L=6, kappa=0.18, w0=0.001,
        n_chains=16, n_warmup=120, n_meas=80, n_steps=8, init_eps=0.12,
        n_blocks_per_chain=1, seed=8181, device="cpu", pt_cache=pt_t2, measure_explicit_4pt=False, verbose=False,
    )

    bridge = w44_mod.load_bridge()
    eng_kin_only = bridge.RedTTHMCEngine(
        Nt=8, k_max=1, L=6, kappa=0.18, w0=0.50, kinetic_order=6,
        use_confining_completion=False, include_v3=False, include_v4_curv=False, include_v4_lich=False,
    )
    torch.manual_seed(8182)
    u_k = eng_kin_only.apply_M_power(torch.randn((16, 8, eng_kin_only.M, 2, 2), dtype=torch.float64), -0.5)
    S_c, g_c = eng_kin_only.action_and_grad(u_k)
    g0_k_vals = []
    for it in range(120):
        xi = torch.randn_like(u_k)
        p = eng_kin_only.apply_M_power(xi, 0.5)
        H0 = S_c + 0.5 * xi.square().sum(dim=(1, 2, 3, 4))
        un = u_k.clone()
        pn = p - 0.5 * 0.14 * g_c
        for st in range(6):
            un = un + 0.14 * eng_kin_only.apply_M_power(pn, -1.0)
            Sn, gn = eng_kin_only.action_and_grad(un)
            pn = pn - (0.14 if st < 5 else 0.07) * gn
        dH = Sn + 0.5 * (pn * eng_kin_only.apply_M_power(pn, -1.0)).sum(dim=(1, 2, 3, 4)) - H0
        acc = torch.log(torch.clamp(torch.rand(16, dtype=torch.float64), min=1e-30)) < -dH
        u_k = torch.where(acc.view(16, 1, 1, 1, 1), un, u_k)
        S_c = torch.where(acc, Sn, S_c)
        g_c = torch.where(acc.view(16, 1, 1, 1, 1), gn, g_c)
        if it >= 40:
            g0_k_vals.append(u_k.square().mean(dim=(1, 2, 3, 4)).numpy())
    g0_k_arr = np.array(g0_k_vals).mean(axis=0)
    dg_kin = float((g0_k_arr.mean() - G0_free) / (0.18 ** 2))
    dg_kin_se = float(g0_k_arr.std(ddof=1) / math.sqrt(len(g0_k_arr)) / (0.18 ** 2))

    # Measure mean(damp) across slices vs min_damp (mean_min_damp) on thermal configs at w0=0.001
    # Exact slicewise check via Nt=1 slices of u_k
    eng_1s = bridge.RedTTHMCEngine(Nt=1, k_max=1, L=6, kappa=0.18, w0=0.001, kinetic_order=0)
    with torch.no_grad():
        d_slices = eng_1s.action_components(u_k.reshape(-1, 1, eng_1s.M, 2, 2))["min_damp"].reshape(16, 8)
        mean_slice_damp = float(d_slices.mean().item())
        mean_min_slice_damp = float(d_slices.amin(dim=1).mean().item())

    # 3. CPU check of w0=0 instability probe at kappa=0.18
    w0z_cpu = w44_mod.probe_unregulated_w0_zero_instability(
        Nt=6, k_max=1, L=6, kappa=0.18, n_chains=12, n_steps_mc=45, hot_scale=2.0, seed=707, device="cpu"
    )
    alpha3_obs = float(w0z_cpu["observed_coherent_alpha3"])
    analytic_barrier = 4.0 / (27.0 * (0.18 ** 2) * (0.943011 ** 2))

    return {
        "exact_1loop_all_mode_dG0_components_Nt8_L6": ol_comp,
        "phase_diagram_audit_by_kappa": t2_audit,
        "cpu_w0_0001_kappa0.18_step_size_check": {
            "init_eps_0.05": {
                "final_eps": r_eps05["config"]["final_eps"],
                "acc": r_eps05["diagnostics"]["acceptance_rate"],
                "rhat": r_eps05["diagnostics"]["action_split_rhat"],
                "tau_int": r_eps05["diagnostics"]["tau_int_action"],
                "SD": r_eps05["diagnostics"]["schwinger_dyson_mean"],
                "creutz": r_eps05["diagnostics"]["creutz_exp_neg_dH"],
                "dG0_over_k2": (r_eps05["two_point"]["all_mode_G0_mean"] - G0_free) / (0.18 ** 2),
                "dG0_over_k2_se": r_eps05["two_point"]["all_mode_G0_se"] / (0.18 ** 2),
            },
            "init_eps_0.12": {
                "final_eps": r_eps12["config"]["final_eps"],
                "acc": r_eps12["diagnostics"]["acceptance_rate"],
                "rhat": r_eps12["diagnostics"]["action_split_rhat"],
                "tau_int": r_eps12["diagnostics"]["tau_int_action"],
                "SD": r_eps12["diagnostics"]["schwinger_dyson_mean"],
                "creutz": r_eps12["diagnostics"]["creutz_exp_neg_dH"],
                "dG0_over_k2": (r_eps12["two_point"]["all_mode_G0_mean"] - G0_free) / (0.18 ** 2),
                "dG0_over_k2_se": r_eps12["two_point"]["all_mode_G0_se"] / (0.18 ** 2),
            },
            "pure_kin_only_dG0_over_k2": dg_kin,
            "pure_kin_only_dG0_over_k2_se": dg_kin_se,
            "exact_1loop_kin_tadpole": kin_tad_1loop,
            "mean_slice_damp_at_w0_0001": mean_slice_damp,
            "mean_min_slice_damp_at_w0_0001": mean_min_slice_damp,
        },
        "cpu_w0_zero_probe_kappa0.18": w0z_cpu,
        "analytic_barrier_kappa0.18": analytic_barrier,
        "alpha3_obs": alpha3_obs,
    }


# =============================================================================
# Pillar 4: OS Reflection Positivity, L10_kap0.12 Outlier, Stelle & Fuzzy-S^2_N
# =============================================================================
def audit_os_positivity_and_fuzzy_scaling(w44_mod, w44_json: dict[str, Any]) -> dict[str, Any]:
    omap = w44_mod.load_omap()

    # 1. Audit all 120 Hankel matrices + Stelle Toeplitz behavior across Task 3
    hankel_all = []
    stelle_audit = []
    for e in w44_json["task1_4pt_ensembles"]:
        lbl = e["label"]
        Nt = e["config"]["Nt"]
        kt2 = 4.0 * np.sin(math.pi * np.arange(Nt, dtype=np.float64) / float(Nt)) ** 2
        for ch, chd in e["os_reflection_positivity"].items():
            for mname in ("H_site", "H_link"):
                md = chd["matrices"][mname]
                hankel_all.append({
                    "label": lbl, "channel": ch, "matrix": mname,
                    "lambda_min": md["lambda_min"], "lambda_min_se": md["lambda_min_se"],
                    "z_below_zero": md["z_below_zero"], "psd_within_3sigma": md["psd_within_3sigma"],
                })
            st = chd["stelle_tamper"]
            C_obs = np.array(chd["correlator_mean"], dtype=np.float64)
            m2_st = 3.0 if ch == "one_graviton_shell1" else 0.25
            G_ghost = np.fft.ifft(1.0 / (kt2 + 1.0 + m2_st)).real
            scale_used = 0.85 * abs(C_obs[0]) / max(G_ghost[0], 1e-12)
            C_tilde = np.fft.fft(C_obs).real
            G_tilde = np.fft.fft(G_ghost).real
            max_toep_safe_scale = float(np.min(C_tilde / G_tilde))

            # Check Toeplitz-safe Stelle tamper (0.95 * max_toep_safe_scale, and unit_1.0 for 1g)
            C_toep_safe = C_obs - 0.95 * max_toep_safe_scale * G_ghost
            ms_safe = omap._build_os_matrices(C_toep_safe)
            entry_st = {
                "label": lbl, "channel": ch,
                "w44_scale_used": scale_used,
                "max_toeplitz_safe_scale": max_toep_safe_scale,
                "w44_H_site_sub_min": st["H_site_sub_lambda_min"],
                "w44_H_site_sub_z": st["z_below_zero"],
                "w44_M_toeplitz_min": st["M_toeplitz_lambda_min"],
                "toep_safe_95_H_site_sub_min": float(np.linalg.eigvalsh(ms_safe["H_site_sub"])[0]),
                "toep_safe_95_M_toeplitz_min": float(np.linalg.eigvalsh(ms_safe["M_toeplitz"])[0]),
                "toep_safe_95_z_approx": float(-np.linalg.eigvalsh(ms_safe["H_site_sub"])[0] / max(st["H_site_sub_se"], 1e-15)),
            }
            if ch == "one_graviton_shell1":
                C_unit = C_obs - 1.0 * G_ghost
                ms_u = omap._build_os_matrices(C_unit)
                entry_st["unit_residue_H_site_sub_min"] = float(np.linalg.eigvalsh(ms_u["H_site_sub"])[0])
                entry_st["unit_residue_M_toeplitz_min"] = float(np.linalg.eigvalsh(ms_u["M_toeplitz"])[0])
                entry_st["unit_residue_z_approx"] = float(-np.linalg.eigvalsh(ms_u["H_site_sub"])[0] / max(st["H_site_sub_se"], 1e-15))
            stelle_audit.append(entry_st)

    # 2. Forensic Wishart level-repulsion simulation for L10_kap0.12 one_graviton_shell1 H_site
    e10 = next(e for e in w44_json["task1_4pt_ensembles"] if e["label"] == "L10_kap0.12")
    c1g = e10["os_reflection_positivity"]["one_graviton_shell1"]
    pt10 = w44_mod.Lattice4PtPerturbationTheory(Nt=10, k_max=1, L=10)
    pred10 = omap.predict_correlator_at_kappa(pt10.oneloop_2pt, 0.12)
    G_dyson = np.array(pred10["per_shell"]["1"]["G_dyson_1loop"], dtype=np.float64)
    G_dyson_kt = np.fft.fft(G_dyson).real
    exact_evals_10 = np.linalg.eigvalsh(omap._build_os_matrices(G_dyson)["H_site"]).tolist()

    c_se0 = float(c1g["correlator_se"][0])
    var_1cfg_c0 = (2.0 / (12.0 * 10.0 * 10.0)) * float(np.sum(G_dyson_kt ** 2))
    n_indep_eff = var_1cfg_c0 / (128.0 * (c_se0 ** 2))
    df_eff = int(round(12.0 * n_indep_eff))

    rng = np.random.default_rng(2026)
    K_blk = 128
    n_trials = 1500
    w_lmins, w_zs = [], []
    for _ in range(n_trials):
        P = np.zeros((K_blk, 10), dtype=np.float64)
        P[:, 0] = G_dyson_kt[0] * rng.chisquare(df_eff, size=K_blk) / df_eff
        P[:, 5] = G_dyson_kt[5] * rng.chisquare(df_eff, size=K_blk) / df_eff
        for kt in (1, 2, 3, 4):
            pk = G_dyson_kt[kt] * rng.chisquare(2 * df_eff, size=K_blk) / (2.0 * df_eff)
            P[:, kt] = pk
            P[:, 10 - kt] = pk
        B10 = np.fft.ifft(P, axis=1).real
        C_m = B10.mean(axis=0)
        lm = float(np.linalg.eigvalsh(omap._build_os_matrices(C_m)["H_site"])[0])
        tot = B10.sum(axis=0)
        jk = np.array([np.linalg.eigvalsh(omap._build_os_matrices((tot - B10[b]) / (K_blk - 1))["H_site"])[0] for b in range(K_blk)])
        se = float(math.sqrt(((K_blk - 1.0) / K_blk) * np.sum((jk - jk.mean()) ** 2)))
        w_lmins.append(lm)
        w_zs.append(-lm / se if lm < 0.0 else 0.0)
    w_lmins_arr = np.array(w_lmins)
    w_zs_arr = np.array(w_zs)

    # 3. Task 4 Fuzzy-S^2_N deterministic O(1/N^2) vs HMC noise-floor audit
    basis = w44_mod._build_orthonormal_s2_divfree_basis(n_th=24, n_ph=48)
    cont = w44_mod.RedTTContinuumS2HMCEngine(Nt=4, kappa=0.08, w0=0.50, kinetic_order=4, s2_basis=basis)
    torch.manual_seed(2026)
    u_th = cont.apply_M_power(torch.randn((8, 4, cont.K), dtype=torch.float64), -0.5)
    co_c = cont.action_components(u_th)
    v4l_c = float(co_c["V4_lich_sum"].mean().item())
    v3_c = float(co_c["V3_sum"].abs().mean().item())
    v4c_c = float(co_c["V4_curv_sum"].abs().mean().item())

    N_vals = [8, 12, 16, 24, 32]
    det_sym = []
    for Nv in N_vals:
        fz = w44_mod.RedTTFuzzyNHMCEngine(N=Nv, Nt=4, kappa=0.08, w0=0.50, parity_sym=True, kinetic_order=4, s2_basis=basis)
        co_n = fz.action_components(u_th)
        det_sym.append({
            "N": Nv,
            "div_rms": float(co_n["div_rms"].mean().item()),
            "V4_lich_rel_err": float((co_n["V4_lich_sum"] - co_c["V4_lich_sum"]).abs().mean().item()) / abs(v4l_c),
            "V3_rel_err": float((co_n["V3_sum"] - co_c["V3_sum"]).abs().mean().item()) / v3_c,
            "V4_curv_rel_err": float((co_n["V4_curv_sum"] - co_c["V4_curv_sum"]).abs().mean().item()) / v4c_c,
        })
    det_v4l_exp = float(-np.polyfit(np.log(N_vals[1:]), np.log([x["V4_lich_rel_err"] for x in det_sym[1:]]), 1)[0])
    det_div_exp = float(-np.polyfit(np.log(N_vals[1:]), np.log([x["div_rms"] for x in det_sym[1:]]), 1)[0])

    # Weighted 1/N^2 fit on Task 4 GPU V4_lich_red_mean + W_tree_fuzzy exponent
    t4_runs = w44_json["task4_fuzzy_s2n_runs"]
    sym_runs = sorted([r for r in t4_runs if r["N"] is not None and r["parity_sym"]], key=lambda r: r["N"])
    cont_run = next(r for r in t4_runs if r["N"] is None)
    x_inv2 = np.array([1.0 / (r["N"] ** 2) for r in sym_runs] + [0.0], dtype=np.float64)
    y_v4l = np.array([r["V4_lich_red_mean"] for r in sym_runs] + [cont_run["V4_lich_red_mean"]], dtype=np.float64)
    s_v4l = np.array([r["V4_lich_red_se"] for r in sym_runs] + [cont_run["V4_lich_red_se"]], dtype=np.float64)
    wt_v4l = 1.0 / (s_v4l ** 2)
    X_v4l = np.column_stack([np.ones_like(x_inv2), x_inv2])
    beta_v4l = np.linalg.inv(X_v4l.T @ (wt_v4l[:, None] * X_v4l)) @ (X_v4l.T @ (wt_v4l * y_v4l))
    chi2_v4l = float(np.sum(wt_v4l * (y_v4l - X_v4l @ beta_v4l) ** 2))

    N_tail = np.array([r["N"] for r in sym_runs if r["N"] >= 12], dtype=np.float64)
    w_fz_err = np.array([abs(r["W_tree_fuzzy_mean"] - cont_run["W_tree_fuzzy_mean"]) / abs(cont_run["W_tree_fuzzy_mean"]) for r in sym_runs if r["N"] >= 12])
    w_fz_exp = float(-np.polyfit(np.log(N_tail), np.log(w_fz_err), 1)[0])

    t4_stelle_neg_toep = sum(1 for r in t4_runs if r["os_2g_scalar_conn"]["stelle_tamper"]["M_toeplitz_lambda_min"] < 0.0)

    return {
        "hankel_120_summary": {
            "total_tests": len(hankel_all),
            "passed_within_3sigma": sum(1 for x in hankel_all if x["psd_within_3sigma"]),
            "two_graviton_passed": sum(1 for x in hankel_all if x["channel"].startswith("two_graviton") and x["psd_within_3sigma"]),
            "two_graviton_total": sum(1 for x in hankel_all if x["channel"].startswith("two_graviton")),
            "max_z_below_zero": max(x["z_below_zero"] for x in hankel_all),
            "outlier": next(x for x in hankel_all if not x["psd_within_3sigma"]),
        },
        "l10_kap012_outlier_forensics": {
            "exact_dyson_H_site_evals": exact_evals_10,
            "near_nullspace_dim_lt_1e4": sum(1 for ev in exact_evals_10 if ev < 1e-4),
            "inferred_n_indep_per_block": n_indep_eff,
            "wishart_mc_trials": n_trials,
            "wishart_mean_lmin": float(w_lmins_arr.mean()),
            "wishart_frac_negative": float(np.mean(w_lmins_arr < 0.0)),
            "wishart_frac_z_gt_2": float(np.mean(w_zs_arr > 2.0)),
            "wishart_frac_z_gt_3": float(np.mean(w_zs_arr > 3.0)),
            "wishart_max_z": float(w_zs_arr.max()),
        },
        "stelle_tamper_normalization_audit": {
            "task3_total_tests": len(stelle_audit),
            "task3_w44_negative_M_toeplitz_count": sum(1 for x in stelle_audit if x["w44_M_toeplitz_min"] < 0.0),
            "task3_toep_safe_95_positive_M_toeplitz_count": sum(1 for x in stelle_audit if x["toep_safe_95_M_toeplitz_min"] > 0.0),
            "task3_toep_safe_95_min_z_rejection": min(x["toep_safe_95_z_approx"] for x in stelle_audit),
            "task3_1g_unit_residue_positive_M_toeplitz_count": sum(1 for x in stelle_audit if x.get("unit_residue_M_toeplitz_min", -1.0) > 0.0),
            "task3_1g_unit_residue_min_z_rejection": min(x["unit_residue_z_approx"] for x in stelle_audit if "unit_residue_z_approx" in x),
            "task4_total_runs": len(t4_runs),
            "task4_w44_negative_M_toeplitz_count": t4_stelle_neg_toep,
            "sample_l10_kap012_1g": next(x for x in stelle_audit if x["label"] == "L10_kap0.12" and x["channel"] == "one_graviton_shell1"),
        },
        "fuzzy_s2n_scaling_audit": {
            "deterministic_sym_by_N": det_sym,
            "deterministic_V4_lich_exponent": det_v4l_exp,
            "deterministic_div_rms_exponent": det_div_exp,
            "hmc_weighted_V4_lich_invN2_fit": {"c0": float(beta_v4l[0]), "c1": float(beta_v4l[1]), "chi2": chi2_v4l, "dof": 4},
            "hmc_W_tree_fuzzy_exponent": w_fz_exp,
            "hmc_mode0_c4_max_z": max(abs(r["mode0_4pt_cumulant_c"]) / max(r["mode0_4pt_cumulant_se"], 1e-15) for r in t4_runs),
        },
    }


# =============================================================================
# Pillar 5: GPU-CPU Deterministic & HMC Spot Parity
# =============================================================================
def audit_cpu_gpu_spot_parity(w44_mod, w44_json: dict[str, Any]) -> dict[str, Any]:
    # 1. Exact deterministic parity of curated channels across L=6, 8, 10
    curated_parity: dict[str, Any] = {}
    for L_v in (6, 8, 10):
        pt = w44_mod.Lattice4PtPerturbationTheory(Nt=L_v, k_max=1, L=L_v)
        cur = pt.build_curated_momentum_helicity_channels()
        ext = w44_json["task1_kappa_extrapolation_and_1loop"][str(L_v)]["explicit_channel_fits"]
        curated_parity[str(L_v)] = {
            "tree_max_abs_diff": max(abs(cur[c]["tree_exact"] - ext[c]["exact_tree_theory"]) for c in ext),
            "oneloop_max_abs_diff": max(abs(cur[c]["oneloop_exact"] - ext[c]["exact_1loop_slope_theory"]) for c in ext),
        }

    # 2. Recompute Task 4 scaling summary from task4_fuzzy_s2n_runs
    t4_runs = w44_json["task4_fuzzy_s2n_runs"]
    sym_fz = [r for r in t4_runs if r["N"] is not None and r["parity_sym"]]
    tamper_fz = [r for r in t4_runs if r["N"] is not None and not r["parity_sym"]]
    cont_fz = next(r for r in t4_runs if r["N"] is None)
    recomp_t4 = w44_mod.analyze_fuzzy_s2n_scaling(sym_fz, tamper_fz, cont_fz)
    orig_t4 = w44_json["task4_fuzzy_s2n_scaling_summary"]
    t4_summary_diffs = {
        "sym_div_rms_exponent_diff": abs(recomp_t4["sym_div_rms_exponent"] - orig_t4["sym_div_rms_exponent"]),
        "tamper_div_rms_exponent_diff": abs(recomp_t4["tamper_div_rms_exponent"] - orig_t4["tamper_div_rms_exponent"]),
        "sym_V4_lich_exponent_diff": abs(recomp_t4["sym_V4_lich_exponent"] - orig_t4["sym_V4_lich_exponent"]),
    }

    # 3. CPU HMC spot parity vs GPU JSON at L=6 (kappa=0.0 and kappa=0.08) and Fuzzy N=8 (sym=True/False)
    pt6 = w44_mod.Lattice4PtPerturbationTheory(Nt=6, k_max=1, L=6)
    cur6 = pt6.build_curated_momentum_helicity_channels()
    hmc_cpu_free = w44_mod.run_4pt_and_os_hmc_ensemble(
        Nt=6, k_max=1, L=6, kappa=0.0, w0=0.50,
        n_chains=16, n_warmup=25, n_meas=60, n_steps=6, init_eps=0.16,
        n_blocks_per_chain=2, seed=9100, device="cpu", pt_cache=pt6, curated_cache=cur6, verbose=False,
    )
    hmc_cpu_k08 = w44_mod.run_4pt_and_os_hmc_ensemble(
        Nt=6, k_max=1, L=6, kappa=0.08, w0=0.50,
        n_chains=16, n_warmup=30, n_meas=60, n_steps=6, init_eps=0.14,
        n_blocks_per_chain=2, seed=9108, device="cpu", pt_cache=pt6, curated_cache=cur6, verbose=False,
    )
    gpu_l6_00 = next(e for e in w44_json["task1_4pt_ensembles"] if e["label"] == "L6_kap0.00")
    gpu_l6_08 = next(e for e in w44_json["task1_4pt_ensembles"] if e["label"] == "L6_kap0.08")

    def _z(c_m: float, c_se: float, g_m: float, g_se: float) -> float:
        return (c_m - g_m) / math.sqrt(c_se ** 2 + g_se ** 2 + 1e-30)

    basis16 = w44_mod._build_orthonormal_s2_divfree_basis(n_th=16, n_ph=32)
    fz8_sym_cpu = w44_mod.run_fuzzy_s2n_4pt_os_ensemble(
        N=8, Nt=8, kappa=0.08, w0=0.50, parity_sym=True,
        n_chains=12, n_warmup=20, n_meas=40, n_steps=6, n_blocks_per_chain=2,
        seed=9708, device="cpu", s2_basis=basis16, verbose=False,
    )
    fz8_tmp_cpu = w44_mod.run_fuzzy_s2n_4pt_os_ensemble(
        N=8, Nt=8, kappa=0.08, w0=0.50, parity_sym=False,
        n_chains=12, n_warmup=20, n_meas=40, n_steps=6, n_blocks_per_chain=2,
        seed=9708, device="cpu", s2_basis=basis16, verbose=False,
    )
    fz8_sym_gpu = next(r for r in t4_runs if r["N"] == 8 and r["parity_sym"])
    fz8_tmp_gpu = next(r for r in t4_runs if r["N"] == 8 and not r["parity_sym"])

    return {
        "curated_pt_parity_vs_json": curated_parity,
        "task4_summary_recompute_diffs": t4_summary_diffs,
        "cpu_vs_gpu_L6_kap0.00": {
            "G0_z": _z(hmc_cpu_free["two_point"]["all_mode_G0_mean"], hmc_cpu_free["two_point"]["all_mode_G0_se"], gpu_l6_00["two_point"]["all_mode_G0_mean"], gpu_l6_00["two_point"]["all_mode_G0_se"]),
            "W_tree_conn_z": _z(hmc_cpu_free["full_lattice_4pt_channels"]["W_tree"]["gamma4_conn_hmc"], hmc_cpu_free["full_lattice_4pt_channels"]["W_tree"]["gamma4_conn_se"], gpu_l6_00["full_lattice_4pt_channels"]["W_tree"]["gamma4_conn_hmc"], gpu_l6_00["full_lattice_4pt_channels"]["W_tree"]["gamma4_conn_se"]),
            "elastic_drop_wick2_z": hmc_cpu_free["explicit_4pt_channels"]["elastic_2to2_paired_static"]["gamma4_tamper_drop_wick2"] / max(hmc_cpu_free["explicit_4pt_channels"]["elastic_2to2_paired_static"]["gamma4_G2amp_se"], 1e-12),
        },
        "cpu_vs_gpu_L6_kap0.08": {
            "G0_z": _z(hmc_cpu_k08["two_point"]["all_mode_G0_mean"], hmc_cpu_k08["two_point"]["all_mode_G0_se"], gpu_l6_08["two_point"]["all_mode_G0_mean"], gpu_l6_08["two_point"]["all_mode_G0_se"]),
            "W_tree_over_k2_z": _z(hmc_cpu_k08["full_lattice_4pt_channels"]["W_tree"]["gamma4_conn_over_k2_hmc"], hmc_cpu_k08["full_lattice_4pt_channels"]["W_tree"]["gamma4_conn_over_k2_se"], gpu_l6_08["full_lattice_4pt_channels"]["W_tree"]["gamma4_conn_over_k2_hmc"], gpu_l6_08["full_lattice_4pt_channels"]["W_tree"]["gamma4_conn_over_k2_se"]),
            "O_V3ex_over_k2_z": _z(hmc_cpu_k08["full_lattice_4pt_channels"]["O_V3ex"]["gamma4_conn_over_k2_hmc"], hmc_cpu_k08["full_lattice_4pt_channels"]["O_V3ex"]["gamma4_conn_over_k2_se"], gpu_l6_08["full_lattice_4pt_channels"]["O_V3ex"]["gamma4_conn_over_k2_hmc"], gpu_l6_08["full_lattice_4pt_channels"]["O_V3ex"]["gamma4_conn_over_k2_se"]),
            "nonpair_dyn_z": _z(hmc_cpu_k08["explicit_4pt_channels"]["nonpair_dynamic_all"]["gamma4_over_k2_hmc"], hmc_cpu_k08["explicit_4pt_channels"]["nonpair_dynamic_all"]["gamma4_over_k2_se"], gpu_l6_08["explicit_4pt_channels"]["nonpair_dynamic_all"]["gamma4_over_k2_hmc"], gpu_l6_08["explicit_4pt_channels"]["nonpair_dynamic_all"]["gamma4_over_k2_se"]),
            "all_os_psd_within_3sigma": all(
                hmc_cpu_k08["os_reflection_positivity"][ch]["matrices"][mat]["psd_within_3sigma"]
                for ch in hmc_cpu_k08["os_reflection_positivity"] for mat in ("H_site", "H_link", "M_toeplitz")
            ),
        },
        "cpu_vs_gpu_fuzzy_N8_sym": {
            "div_rms_rel_diff": abs(fz8_sym_cpu["ensemble_div_rms"] - fz8_sym_gpu["ensemble_div_rms"]) / max(fz8_sym_gpu["ensemble_div_rms"], 1e-12),
            "G0_z": _z(fz8_sym_cpu["all_mode_G0_mean"], fz8_sym_cpu["all_mode_G0_se"], fz8_sym_gpu["all_mode_G0_mean"], fz8_sym_gpu["all_mode_G0_se"]),
            "V4_lich_z": _z(fz8_sym_cpu["V4_lich_red_mean"], fz8_sym_cpu["V4_lich_red_se"], fz8_sym_gpu["V4_lich_red_mean"], fz8_sym_gpu["V4_lich_red_se"]),
            "W_tree_fuzzy_z": _z(fz8_sym_cpu["W_tree_fuzzy_mean"], fz8_sym_cpu["W_tree_fuzzy_se"], fz8_sym_gpu["W_tree_fuzzy_mean"], fz8_sym_gpu["W_tree_fuzzy_se"]),
        },
        "cpu_vs_gpu_fuzzy_N8_tamper": {
            "div_rms_rel_diff": abs(fz8_tmp_cpu["ensemble_div_rms"] - fz8_tmp_gpu["ensemble_div_rms"]) / max(fz8_tmp_gpu["ensemble_div_rms"], 1e-12),
            "W_tree_fuzzy_z": _z(fz8_tmp_cpu["W_tree_fuzzy_mean"], fz8_tmp_cpu["W_tree_fuzzy_se"], fz8_tmp_gpu["W_tree_fuzzy_mean"], fz8_tmp_gpu["W_tree_fuzzy_se"]),
        },
    }


def run_full_redteam_audit(full_1loop_L_list: tuple[int, ...] = (6, 8, 10)) -> dict[str, Any]:
    t0 = time.monotonic()
    torch.manual_seed(2026)
    np.random.seed(2026)

    w44_mod = load_w44_readonly()
    w44_json = load_w44_json()

    p1_int = audit_integrity_and_regulator_purity(w44_mod, w44_json)
    p1_hmc = audit_hmc_exactness_and_forces(w44_mod, w44_json)
    p2_4pt = audit_4pt_wick_replica_and_pt(w44_mod, w44_json, full_1loop_L_list=full_1loop_L_list)
    p3_w0 = audit_w0_phase_diagram_and_instability(w44_mod, w44_json)
    p4_os = audit_os_positivity_and_fuzzy_scaling(w44_mod, w44_json)
    p5_par = audit_cpu_gpu_spot_parity(w44_mod, w44_json)

    results = {
        "audit_id": "W4.5-RT-W44",
        "target_track": "wave4-nonpert-4pt-hmc-gpu",
        "execution_mode": "100_percent_local_cpu",
        "modal_gpu_launches": 0,
        "elapsed_seconds": round(time.monotonic() - t0, 4),
        "pillar1_integrity_and_purity": p1_int,
        "pillar1_hmc_exactness_and_forces": p1_hmc,
        "pillar2_4pt_wick_replica_and_pt": p2_4pt,
        "pillar3_w0_phase_diagram": p3_w0,
        "pillar4_os_positivity_and_fuzzy": p4_os,
        "pillar5_cpu_gpu_spot_parity": p5_par,
    }
    return sanitize_json(results)


def main() -> None:
    fast_mode = "--fast" in sys.argv
    L_list = (6,) if fast_mode else (6, 8, 10)
    res = run_full_redteam_audit(full_1loop_L_list=L_list)
    out_path = OUT_DIR / "results_redteam_w44.json"
    out_path.write_text(json.dumps(res, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"=== W4.5-RT-W44 RED-TEAM AUDIT COMPLETE ({res['elapsed_seconds']}s) ===", flush=True)
    print("  All SHA-256 verified:", res["pillar1_integrity_and_purity"]["all_sha256_verified"], flush=True)
    print("  FD grad max rel err:", max(v["max_rel_err"] for v in res["pillar1_hmc_exactness_and_forces"]["finite_diff_gradient_checks"].values()), flush=True)
    for L_s, d_l in res["pillar2_4pt_wick_replica_and_pt"]["full_lattice_pt_by_L"].items():
        cw = d_l["comparison_vs_hmc"]["W_tree"]
        cv = d_l["comparison_vs_hmc"]["O_V3ex"]
        print(f"  L={L_s} W_tree tree={cw['exact_tree']:.2f} vs HMC={cw['hmc_intercept']:.2f} (z={cw['z_intercept_vs_exact_tree']:+.2f}); 1loop={cw.get('exact_1loop_slope', 0):.1f} vs HMC={cw['hmc_slope']:.1f} (z={cw.get('z_slope_vs_exact_1loop', 0):+.2f})", flush=True)
        print(f"  L={L_s} O_V3ex tree={cv['exact_tree']:.2f} vs HMC={cv['hmc_intercept']:.2f} (z={cv['z_intercept_vs_exact_tree']:+.2f}); 1loop={cv.get('exact_1loop_slope', 0):.1f} vs HMC={cv['hmc_slope']:.1f} (z={cv.get('z_slope_vs_exact_1loop', 0):+.2f})", flush=True)
    print(f"  Wrote {out_path}", flush=True)


if __name__ == "__main__":
    main()
