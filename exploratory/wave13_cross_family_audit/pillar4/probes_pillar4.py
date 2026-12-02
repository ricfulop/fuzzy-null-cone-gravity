#!/usr/bin/env python3
"""Wave 13 cross-family adversarial audit of Wave 12 Pillar 4 (QEC, holography, MMI, Type II_1 JLMS).

Standalone probe suite. It imports the original Wave 12 functions read-only (never calls the
run_module* entry points, which write JSON/figures) and writes only inside this directory:

    probe_results_pillar4.json, decisions_pillar4.tsv, lean_vacuity_checks_pillar4.lean

Usage:
    python3 probes_pillar4.py            # full mode (about 5-10 min on 2 threads)
    python3 probes_pillar4.py --quick    # quick mode (under 3 min)

Each probe is a function probe_<name>() returning a JSON-serialisable dict.
"""

from __future__ import annotations

import sys

sys.dont_write_bytecode = True

import argparse  # noqa: E402
import csv  # noqa: E402
import datetime as dt  # noqa: E402
import itertools  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import os  # noqa: E402
import shutil  # noqa: E402
import subprocess  # noqa: E402
import tempfile  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402
from typing import Any, Callable, Dict, List, Sequence, Tuple  # noqa: E402

import numpy as np  # noqa: E402
import scipy.linalg as la  # noqa: E402
import scipy.optimize as opt  # noqa: E402

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
W12 = REPO / "exploratory" / "wave12_pillar4_qec_holography_and_mmi"
OUT_JSON = HERE / "probe_results_pillar4.json"
OUT_TSV = HERE / "decisions_pillar4.tsv"
LEAN_VAC = HERE / "lean_vacuity_checks_pillar4.lean"
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
ALLOWED_PREFIX = "exploratory/wave13_cross_family_audit/"
OWN_PREFIX = "exploratory/wave13_cross_family_audit/pillar4/"

sys.path.insert(0, str(W12))

QUICK = False

# Lazily imported Wave 12 modules (module4a/4d run small BFGS optimisations at import, no file writes).
_MODS: Dict[str, Any] = {}


def mods() -> Dict[str, Any]:
    if not _MODS:
        import common_pillar4_qec as C
        import module4a_uq_diamond_qec_petz as A
        import module4b_curvature_h2_vs_s2_mmi_phase as B
        import module4c_typeII1_clock_jlms_entropy as M4C
        import module4d_spin1_higher_bond_and_jlms_phase as D

        _MODS.update({"C": C, "A": A, "B": B, "M4C": M4C, "D": D})
    return _MODS


# =============================================================================
# Generic helpers
# =============================================================================


def to_jsonable(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): to_jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_jsonable(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return to_jsonable(obj.tolist())
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        if not math.isfinite(v):
            return str(v)
        return v
    if isinstance(obj, complex):
        return {"re": to_jsonable(obj.real), "im": to_jsonable(obj.imag)}
    return obj


def polar(v: np.ndarray) -> np.ndarray:
    """V (V^dag V)^{-1/2}: the polar/Lowdin orthonormalisation used by the Wave 12 pipeline."""
    g = v.conj().T @ v
    ev, ec = la.eigh(0.5 * (g + g.conj().T))
    return v @ ((ec / np.sqrt(ev)) @ ec.conj().T)


def iso_err(v: np.ndarray) -> float:
    return float(np.linalg.norm(v.conj().T @ v - np.eye(v.shape[1])))


def projector(v: np.ndarray) -> np.ndarray:
    q, _ = np.linalg.qr(v)
    return q @ q.conj().T


def rand_c(rng: np.random.Generator, *shape: int) -> np.ndarray:
    return rng.normal(size=shape) + 1j * rng.normal(size=shape)


def k_lab(k: int | None) -> str:
    return "inf" if k is None else str(k)


def loglog_slope(ks: Sequence[int], vals: Sequence[float]) -> float:
    x = np.log(np.array([1.0 / (k + 2.0) for k in ks]))
    y = np.log(np.maximum(np.array(vals, dtype=float), 1e-300))
    return float(np.polyfit(x, y, 1)[0])


def git_status_lines() -> List[str]:
    try:
        out = subprocess.run(
            ["git", "-C", str(REPO), "status", "--porcelain"], capture_output=True, text=True, check=False
        ).stdout
    except OSError:
        return ["<git unavailable>"]
    return [ln for ln in out.splitlines() if ln.strip()]


def foreign_changes(lines: Sequence[str]) -> List[str]:
    bad = []
    for ln in lines:
        path = ln[3:].strip().strip('"')
        if not path.startswith(ALLOWED_PREFIX):
            bad.append(ln)
    return bad


def summarize_1edge(v: np.ndarray, n_legs: int) -> Dict[str, float]:
    C = mods()["C"]
    rows = [C.evaluate_erasure_qec_and_petz(v, n_legs, [i]) for i in range(n_legs)]
    return {
        "max_eps_KL": max(r["eps_KL"] for r in rows),
        "min_F_Petz": min(r["F_Petz"] for r in rows),
        "max_petz_cptp_err": max(r["petz_cptp_err"] for r in rows),
        "isometry_err": rows[0]["isometry_err"],
    }


def summarize_1edge_chi(v: np.ndarray, n_legs: int, chi: int) -> Dict[str, float]:
    D = mods()["D"]
    rows = [D.evaluate_erasure_qec_and_petz_chi(v, n_legs, [i], chi=chi) for i in range(n_legs)]
    return {
        "max_eps_KL": max(r["eps_KL"] for r in rows),
        "min_F_Petz": min(r["F_Petz"] for r in rows),
    }


def explicit_petz_entanglement_fidelity(v: np.ndarray, n_legs: int, erased: Sequence[int], chi: int = 2) -> Tuple[float, float]:
    """Independent Petz map R(X) = sigma^1/2 N^dag(N(sigma)^-1/2 X N(sigma)^-1/2) sigma^1/2, sigma = I/d,
    built from scratch (Kraus form, pseudo-inverse on supp N(sigma)), and its entanglement fidelity
    F = <Phi| (id x R o N)(Phi) |Phi>.  Returns (F, trace-preservation error of R on supp N(sigma))."""
    d = v.shape[1]
    kept = [i for i in range(n_legs) if i not in erased]
    d_a = chi ** len(kept)
    d_b = chi ** len(erased)
    vt = v.reshape([chi] * n_legs + [d]).transpose(kept + list(erased) + [n_legs]).reshape(d_a, d_b, d)
    kraus = [vt[:, b, :] for b in range(d_b)]  # K_b : C^d -> H_A
    rho_a = sum(kb @ kb.conj().T for kb in kraus) / d
    ev, ec = la.eigh(0.5 * (rho_a + rho_a.conj().T))
    keep = ev > 1e-12
    inv_sqrt = (ec[:, keep] / np.sqrt(ev[keep])) @ ec[:, keep].conj().T
    supp = ec[:, keep] @ ec[:, keep].conj().T
    r_kraus = [kb.conj().T @ inv_sqrt / math.sqrt(d) for kb in kraus]  # R_b : H_A -> C^d
    tp = sum(r.conj().T @ r for r in r_kraus)
    tp_err = float(np.linalg.norm(tp - supp))
    f = 0.0
    for r in r_kraus:
        for kb in kraus:
            f += abs(np.trace(r @ kb)) ** 2
    return float(f / d ** 2), tp_err


# =============================================================================
# Probe 1. G_q is the inverse Gram matrix of the fusion basis (whitening is a polar decomposition)
# =============================================================================


def probe_gq_inverse_gram_circularity() -> Dict[str, Any]:
    C = mods()["C"]
    rng = np.random.default_rng(1301)
    cases = [(4, 2, 4), (6, 3, 4), (6, 3, 8), (8, 4, 4), (4, 2, None), (6, 3, None)]
    if not QUICK:
        cases += [(10, 5, 4)]
    rows = []
    for n, s, k in cases:
        irreps = C.build_fusion_tree_irreps(n, k)
        idx_s, gh, gmin, gmax = C.build_gq_half_weight_block(n, k, s)
        cols = []
        for _, tj, mat in irreps:
            s0 = (n - tj) // 2
            c = s - s0
            if 0 <= c <= tj:
                cols.append(mat[idx_s, c])
        bmat = np.column_stack(cols)
        w = gh @ bmat
        ginv = np.linalg.pinv(bmat @ bmat.conj().T)
        g_from_code = gh @ gh
        rel_ginv = float(np.linalg.norm(g_from_code - ginv) / np.linalg.norm(ginv))
        br = rand_c(rng, *bmat.shape)
        u, sv, _ = la.svd(br, full_matrices=False)
        ghr = (u / sv) @ u.conj().T
        wr = ghr @ br
        rows.append(
            {
                "n_legs": n,
                "weight_block_s": s,
                "k": k_lab(k),
                "block_dim": int(len(idx_s)),
                "n_fusion_columns": int(bmat.shape[1]),
                "Gq_eig_min": gmin,
                "Gq_eig_max": gmax,
                "rel_err_Gq_vs_pinv_of_BBdag": rel_ginv,
                "orthonormality_err_Gq_half_times_fusion_basis": iso_err(w),
                "orthonormality_err_same_recipe_random_basis": iso_err(wr),
                "dist_Gq_half_to_identity": float(np.linalg.norm(gh - np.eye(gh.shape[0]))),
            }
        )
    return {
        "claim": "Wenzl-Kirillov G_q^{1/2} whitening restores exact isometry (<1e-13)",
        "code_location": "exploratory/wave12_pillar4_qec_holography_and_mmi/common_pillar4_qec.py:347-369",
        "rows": rows,
        "max_rel_err_Gq_equals_inverse_gram": max(r["rel_err_Gq_vs_pinv_of_BBdag"] for r in rows),
        "max_orthonormality_err_fusion": max(r["orthonormality_err_Gq_half_times_fusion_basis"] for r in rows),
        "max_orthonormality_err_random": max(r["orthonormality_err_same_recipe_random_basis"] for r in rows),
        "verdict": "G_q := (B B^dag)^+ of the code's own fusion-tree basis B, so G_q^{1/2} B is the polar factor of B and is orthonormal for any full-rank B (random included).",
    }


# =============================================================================
# Probe 2. Isometry of glued networks comes from an explicit polar step, not from G_q
# =============================================================================


def _contract_2d(v4: np.ndarray, cup: np.ndarray) -> np.ndarray:
    return np.einsum("ijkaA,ab,blmnB->ijklmnAB", v4, cup, v4).reshape(64, 4)


def probe_isometry_forced_by_polar_step() -> Dict[str, Any]:
    C, A = mods()["C"], mods()["A"]
    rng = np.random.default_rng(1302)
    ks = (4, 8, 32, None) if not QUICK else (4, 32, None)
    rows = []
    for k in ks:
        hc = C.build_uq_half_cell(k)
        t4 = C.get_single_diamond_intertwiners(4, k, 0)
        v4_gq, _, _ = C.apply_gq_half_on_weight(t4, 4, k, 2)
        multi = A.build_multi_diamond_encoders(k)
        t2 = multi["2d_6leg"]["V_raw_alg"]
        v2_gq, _, _ = C.apply_gq_half_on_weight(t2, 6, k, 3)
        v2_iso = multi["2d_6leg"]["V_iso"]
        # Decisive control: replace every U_q vertex tensor by the same random tensor and push it
        # through the identical glue + G_q^{1/2} + polar pipeline.
        vr = rand_c(rng, 2, 2, 2, 2, 2)
        tr = _contract_2d(vr, hc["cup"])
        vr_iso, _, st_r = A._bulk_gq_orthonormalize(tr, 6, k, 3)
        rand_qec = summarize_1edge(vr_iso, 6)
        # Fully random 64x4 map (support outside the weight block too)
        fr = rand_c(rng, 64, 4)
        fr_iso, _, _ = A._bulk_gq_orthonormalize(fr, 6, k, 3)
        row = {
            "k": k_lab(k),
            "single4v_iso_err_raw": iso_err(t4),
            "single4v_iso_err_after_Gq_only": iso_err(v4_gq),
            "single4v_iso_err_euclid_polar_no_Gq": iso_err(polar(t4)),
            "glued2d_iso_err_raw": iso_err(t2),
            "glued2d_iso_err_after_Gq_only": iso_err(v2_gq),
            "glued2d_iso_err_after_Gq_plus_polar": iso_err(v2_iso),
            "glued2d_iso_err_euclid_polar_no_Gq": iso_err(polar(t2)),
            "random_vertex_tensor_glued2d_iso_err_same_pipeline": st_r["isometry_err"],
            "random_vertex_tensor_glued2d_petz_cptp_err": rand_qec["max_petz_cptp_err"],
            "random_vertex_tensor_glued2d_1edge_min_F_Petz": rand_qec["min_F_Petz"],
            "fully_random_64x4_iso_err_same_pipeline": iso_err(fr_iso),
        }
        if (not QUICK) and k == 4:
            t10 = multi["4d_hyp10"]["V_raw_alg"]
            v10_gq, _, _ = C.apply_gq_half_on_weight(t10, 10, k, 5)
            row["hyp10_iso_err_raw"] = iso_err(t10)
            row["hyp10_iso_err_after_Gq_only"] = iso_err(v10_gq)
            row["hyp10_iso_err_after_Gq_plus_polar"] = iso_err(multi["4d_hyp10"]["V_iso"])
        rows.append(row)
    return {
        "claim": "G_q^{1/2} normalization restores exact bulk-to-boundary isometricity (||V^dag V - I||_F < 1e-13) ... whereas naive Euclidean projection fails isometry (0.2236)",
        "code_location": "exploratory/wave12_pillar4_qec_holography_and_mmi/module4a_uq_diamond_qec_petz.py:51-75 (polar step lines 60-65)",
        "rows": rows,
        "max_glued2d_iso_err_after_Gq_only": max(r["glued2d_iso_err_after_Gq_only"] for r in rows),
        "max_random_pipeline_iso_err": max(
            max(r["random_vertex_tensor_glued2d_iso_err_same_pipeline"], r["fully_random_64x4_iso_err_same_pipeline"]) for r in rows
        ),
        "max_random_pipeline_petz_cptp_err": max(r["random_vertex_tensor_glued2d_petz_cptp_err"] for r in rows),
    }


# =============================================================================
# Probe 3. Petz CPTP is an identity of the construction; independent Petz fidelity cross-check
# =============================================================================


def probe_petz_cptp_tautology_and_independent_fidelity() -> Dict[str, Any]:
    C, A, D = mods()["C"], mods()["A"], mods()["D"]
    rng = np.random.default_rng(1303)
    garbage = []
    for n, d in ((4, 2), (5, 2), (6, 4)):
        for label, mat in (
            ("random_scaled", 3.7 * rand_c(rng, 2 ** n, d)),
            ("rank_deficient", np.column_stack([rand_c(rng, 2 ** n, 1)] * d)),
            ("tiny_norm", 1e-6 * rand_c(rng, 2 ** n, d)),
        ):
            errs = [C.evaluate_erasure_qec_and_petz(mat, n, list(c))["petz_cptp_err"] for c in itertools.combinations(range(n), 1)]
            garbage.append({"n_legs": n, "d_bulk": d, "input": label, "iso_err_of_input": iso_err(mat), "max_petz_cptp_err": max(errs)})

    cross = []
    v4_iso, _, _ = A._bulk_gq_orthonormalize(C.get_single_diamond_intertwiners(4, 4, 0), 4, 4, 2)
    multi4 = A.build_multi_diamond_encoders(4)
    v2_q0 = multi4["2d_6leg"]["V_iso"][:, [0, 2]]
    happy = A.build_happy_513_encoder()
    t_s1 = D.get_spin1_intertwiners(4, 4)
    v_s1, _ = D._polar_whiten_isometry(D.apply_v1_gq_half_weight0(t_s1, 4, 4)[0])
    for name, v, n, er, chi in (
        ("4v_k4_erase0", v4_iso, 4, [0], 2),
        ("4v_k4_erase1", v4_iso, 4, [1], 2),
        ("4v_k4_erase01", v4_iso, 4, [0, 1], 2),
        ("2d_q0_k4_erase345", v2_q0, 6, [3, 4, 5], 2),
        ("happy_erase01", happy, 5, [0, 1], 2),
        ("spin1_4v_k4_erase0", v_s1, 4, [0], 3),
    ):
        f_ind, tp = explicit_petz_entanglement_fidelity(v, n, er, chi)
        if chi == 2:
            r = C.evaluate_erasure_qec_and_petz(v, n, er)
            rc = D.evaluate_erasure_qec_and_petz_chi(v, n, er, chi=2)
            f_code, eps_code, f_chi, eps_chi = r["F_Petz"], r["eps_KL"], rc["F_Petz"], rc["eps_KL"]
        else:
            rc = D.evaluate_erasure_qec_and_petz_chi(v, n, er, chi=3)
            f_code, eps_code, f_chi, eps_chi = rc["F_Petz"], rc["eps_KL"], rc["F_Petz"], rc["eps_KL"]
        cross.append(
            {
                "case": name,
                "F_Petz_wave12": f_code,
                "F_Petz_independent": f_ind,
                "abs_diff": abs(f_code - f_ind),
                "F_Petz_chi_formula": f_chi,
                "eps_KL_wave12": eps_code,
                "eps_KL_chi_formula": eps_chi,
                "independent_petz_tp_err_on_support": tp,
            }
        )
    return {
        "claim": "Using polar-SVD Petz Kraus operators R_b = V_b U^dag, every recovery channel verifies CPTP to <= 7.93e-15",
        "code_location": "exploratory/wave12_pillar4_qec_holography_and_mmi/common_pillar4_qec.py:486-516",
        "garbage_inputs": garbage,
        "max_cptp_err_on_garbage_inputs": max(g["max_petz_cptp_err"] for g in garbage),
        "independent_fidelity_cross_check": cross,
        "max_abs_diff_F_independent": max(c["abs_diff"] for c in cross),
        "max_abs_diff_F_chi_formula": max(abs(c["F_Petz_wave12"] - c["F_Petz_chi_formula"]) for c in cross),
        "max_abs_diff_eps_chi_formula": max(abs(c["eps_KL_wave12"] - c["eps_KL_chi_formula"]) for c in cross),
    }


# =============================================================================
# Probe 4. Fair (Euclidean polar) control vs G_q whitening vs the raw 'naive' strawman
# =============================================================================


def probe_euclidean_vs_gq_whitening() -> Dict[str, Any]:
    C, A, D = mods()["C"], mods()["A"], mods()["D"]
    ks = (4, 6, 8, 12, 16, 32) if not QUICK else (4, 8, 32)
    rows = []
    for k in ks:
        t4 = C.get_single_diamond_intertwiners(4, k, 0)
        v4g, _, _ = A._bulk_gq_orthonormalize(t4, 4, k, 2)
        g4, e4, r4 = summarize_1edge(v4g, 4), summarize_1edge(polar(t4), 4), summarize_1edge(t4, 4)
        multi = A.build_multi_diamond_encoders(k)
        t2 = multi["2d_6leg"]["V_raw_alg"]
        g2, e2 = summarize_1edge(multi["2d_6leg"]["V_iso"], 6), summarize_1edge(polar(t2), 6)
        wg = C.evaluate_erasure_qec_and_petz(multi["2d_6leg"]["V_iso"][:, [0, 2]], 6, [3, 4, 5])
        we = C.evaluate_erasure_qec_and_petz(polar(t2)[:, [0, 2]], 6, [3, 4, 5])
        ts1 = D.get_spin1_intertwiners(4, k)
        vs1g, _ = D._polar_whiten_isometry(D.apply_v1_gq_half_weight0(ts1, 4, k)[0])
        s1g, s1e = summarize_1edge_chi(vs1g, 4, 3), summarize_1edge_chi(polar(ts1), 4, 3)
        rows.append(
            {
                "k": k,
                "spin_half_4v": {
                    "eps_Gq": g4["max_eps_KL"], "eps_euclid_polar": e4["max_eps_KL"], "eps_raw_unnormalised": r4["max_eps_KL"],
                    "F_Gq": g4["min_F_Petz"], "F_euclid_polar": e4["min_F_Petz"],
                    "ratio_euclid_over_Gq": e4["max_eps_KL"] / g4["max_eps_KL"],
                    "ratio_raw_over_Gq": r4["max_eps_KL"] / g4["max_eps_KL"],
                },
                "spin_half_2d_6leg": {
                    "eps_Gq": g2["max_eps_KL"], "eps_euclid_polar": e2["max_eps_KL"],
                    "F_Gq": g2["min_F_Petz"], "F_euclid_polar": e2["min_F_Petz"],
                    "wedge345_F_Gq": wg["F_Petz"], "wedge345_F_euclid_polar": we["F_Petz"],
                },
                "spin1_4v": {
                    "eps_Gq": s1g["max_eps_KL"], "eps_euclid_polar": s1e["max_eps_KL"],
                    "F_Gq": s1g["min_F_Petz"], "F_euclid_polar": s1e["min_F_Petz"],
                    "ratio_euclid_over_Gq": s1e["max_eps_KL"] / s1g["max_eps_KL"],
                },
            }
        )
    return {
        "claim": "naive non-G_q projection fails isometry (0.2236..1.1325) and inflates 1-edge defects 13x..17x",
        "code_location": "exploratory/wave12_pillar4_qec_holography_and_mmi/module4a_uq_diamond_qec_petz.py:343 (naive = raw unnormalised map); module4d...py:599-603 (Euclidean-whitened control, spin-1 only)",
        "rows": rows,
    }


# =============================================================================
# Probe 5. The invariant inner product is not unique: multiplicity-space metric convention
# =============================================================================


def _full_metric(n: int, k: int | None, weights: Sequence[float]) -> Tuple[np.ndarray, np.ndarray]:
    C = mods()["C"]
    irreps = C.build_fusion_tree_irreps(n, k)
    dim = 2 ** n
    g = np.zeros((dim, dim), dtype=np.complex128)
    gh = np.zeros((dim, dim), dtype=np.complex128)
    for s in range(n + 1):
        idx = np.array([i for i in range(dim) if bin(i).count("1") == s])
        cols = []
        for pi, (_, tj, mat) in enumerate(irreps):
            s0 = (n - tj) // 2
            c = s - s0
            if 0 <= c <= tj:
                cols.append(weights[pi] * mat[idx, c])
        if not cols:
            continue
        bm = np.column_stack(cols)
        mm = bm @ bm.conj().T
        ev, ec = la.eigh(0.5 * (mm + mm.conj().T))
        keep = ev > 1e-12 * max(ev.max(), 1e-300)
        g[np.ix_(idx, idx)] = (ec[:, keep] / ev[keep]) @ ec[:, keep].conj().T
        gh[np.ix_(idx, idx)] = (ec[:, keep] / np.sqrt(ev[keep])) @ ec[:, keep].conj().T
    return g, gh


def _dense_coproduct(n: int, k: int | None) -> Tuple[np.ndarray, np.ndarray]:
    C = mods()["C"]
    dim = 2 ** n
    jp = np.zeros((dim, dim), dtype=np.complex128)
    jm = np.zeros((dim, dim), dtype=np.complex128)
    for i in range(dim):
        e = np.zeros(dim, dtype=np.complex128)
        e[i] = 1.0
        p, m = C.apply_coproduct_jp_jm(n, k, e)
        jp[:, i] = p
        jm[:, i] = m
    return jp, jm


def probe_multiplicity_metric_convention() -> Dict[str, Any]:
    C, A = mods()["C"], mods()["A"]
    rng = np.random.default_rng(1305)
    ks = (4, 6, 8, 12, 16, 32, None) if not QUICK else (4, 8, 32, None)
    p_su2_4 = projector(C.get_single_diamond_intertwiners(4, None, 0))
    n_rand = 4 if not QUICK else 2
    rand_weights = [list(rng.uniform(0.5, 2.0, 6)) for _ in range(n_rand)]
    per_choice: Dict[str, List[Dict[str, Any]]] = {}
    for k in ks:
        irreps = C.build_fusion_tree_irreps(4, k)
        paths = [p for p, _, _ in irreps]
        jp, jm = _dense_coproduct(4, k)
        t4 = C.get_single_diamond_intertwiners(4, k, 0)
        euclid_dist = float(np.linalg.norm(projector(polar(t4)) - p_su2_4))

        def qdim_w(path: Tuple[int, ...]) -> float:
            w = 1.0
            for tj in path[1:]:
                w *= math.sqrt(C.q_int(tj + 1, k) / (tj + 1))
            return w

        last_singlet = max(i for i, (_, tj, _) in enumerate(irreps) if tj == 0)
        choices = {
            "wave12_unit_weights": [1.0] * len(irreps),
            "quantum_dimension_path_weights": [qdim_w(p) for p in paths],
            "second_singlet_path_x2": [2.0 if i == last_singlet else 1.0 for i in range(len(irreps))],
        }
        for r, wts in enumerate(rand_weights):
            choices[f"random_positive_weights_{r}"] = wts[: len(irreps)]
        for name, wts in choices.items():
            g, gh = _full_metric(4, k, wts)
            inv_err = float(np.linalg.norm(g @ jp - jm.conj().T @ g) / np.linalg.norm(g))
            herm_pos = float(np.min(la.eigvalsh(0.5 * (g + g.conj().T))))
            v = polar(gh @ t4)
            s = summarize_1edge(v, 4)
            per_choice.setdefault(name, []).append(
                {
                    "k": k_lab(k),
                    "star_invariance_err_G_Jp_minus_Jm_dag_G": inv_err,
                    "G_min_eig": herm_pos,
                    "max_eps_KL_1edge": s["max_eps_KL"],
                    "min_F_Petz_1edge": s["min_F_Petz"],
                    "dist_code_projector_to_SU2_singlets": float(np.linalg.norm(projector(v) - p_su2_4)),
                    "dist_euclid_polar_q_singlets_to_SU2_singlets": euclid_dist,
                }
            )
    fits = {}
    for name, rows in per_choice.items():
        fin = [r for r in rows if r["k"] != "inf"]
        if len(fin) >= 3:
            fits[name] = loglog_slope([int(r["k"]) for r in fin], [r["max_eps_KL_1edge"] for r in fin])
    k4 = {name: rows[0]["max_eps_KL_1edge"] for name, rows in per_choice.items()}
    k32 = {name: [r for r in rows if r["k"] == "32"][0]["max_eps_KL_1edge"] for name, rows in per_choice.items()}
    return {
        "claim": "Wenzl-Kirillov G_q^{1/2} ... Spin-1/2 singlet diamonds correct 1-edge erasures (F_Petz = 0.999916 at k = 4 ... eps_KL scaling (k+2)^(-3.28))",
        "code_location": "exploratory/wave12_pillar4_qec_holography_and_mmi/common_pillar4_qec.py:296-369 (HW vector Euclidean-normalised, lines 329-330; all fusion paths declared orthonormal)",
        "per_choice": per_choice,
        "eps_KL_exponent_fit_by_choice": fits,
        "k4_max_eps_KL_by_choice": k4,
        "k32_max_eps_KL_by_choice": k32,
        "k4_eps_range_ratio": max(k4.values()) / min(k4.values()),
        "k32_eps_range_ratio": max(k32.values()) / min(k32.values()),
        "max_star_invariance_err_all_choices": max(r["star_invariance_err_G_Jp_minus_Jm_dag_G"] for rows in per_choice.values() for r in rows),
        "min_G_eig_all_choices": min(r["G_min_eig"] for rows in per_choice.values() for r in rows),
        "kinf_max_eps_all_choices": max(r["max_eps_KL_1edge"] for rows in per_choice.values() for r in rows if r["k"] == "inf"),
    }


# =============================================================================
# Probe 5b. The analysed (whitened) codes are not U_q-invariant; invariance was checked on raw tensors
# =============================================================================


def probe_whitened_code_uq_invariance() -> Dict[str, Any]:
    C, A = mods()["C"], mods()["A"]
    ks = (4, 8, 32, None) if not QUICK else (4, 32, None)
    rows = []
    for k in ks:
        t = C.get_single_diamond_intertwiners(4, k, 0)
        v, _, _ = A._bulk_gq_orthonormalize(t, 4, k, 2)
        m = A.build_multi_diamond_encoders(k)
        _, gh = _full_metric(4, k, [1.0] * len(C.build_fusion_tree_irreps(4, k)))
        jp, jm = _dense_coproduct(4, k)
        ghi = np.linalg.inv(gh)
        conj_err = float(max(np.linalg.norm(gh @ jp @ ghi @ v), np.linalg.norm(gh @ jm @ ghi @ v)))
        # operator-Schmidt rank of G_q^{1/2} across the leg cut {0} | {1,2,3}: 1 for a product operator
        op = gh.reshape(2, 8, 2, 8).transpose(0, 2, 1, 3).reshape(4, 64)
        osv = la.svdvals(op)
        rows.append(
            {
                "k": k_lab(k),
                "raw_4v_singlet_invariance_err": C.singlet_invariance_error(t, 4, k),
                "whitened_4v_singlet_invariance_err": C.singlet_invariance_error(v, 4, k),
                "raw_2d6leg_singlet_invariance_err": C.singlet_invariance_error(m["2d_6leg"]["V_raw_alg"], 6, k),
                "whitened_2d6leg_singlet_invariance_err": C.singlet_invariance_error(m["2d_6leg"]["V_iso"], 6, k),
                "whitened_4v_err_under_Gq_conjugated_generators": conj_err,
                "Gq_half_operator_schmidt_rank_leg0_vs_rest": int(np.sum(osv > 1e-10 * osv[0])),
            }
        )
    return {
        "claim": "Multi-diamond gluing ... preserving singlet_invariance_error < 1e-14 (Module 4a); U_q singlet invariance holds to <= 3.16e-16 (Module 4b)",
        "code_location": "exploratory/wave12_pillar4_qec_holography_and_mmi/module4a_uq_diamond_qec_petz.py:190-191 (invariance measured on t_2d before G_q/polar), 278",
        "rows": rows,
    }


# =============================================================================
# Probe 6. k = inf singlet code: 1 erasure correctable (expected for distance 2), 2 erasures not
# =============================================================================


def probe_kinf_singlet_code_distance() -> Dict[str, Any]:
    C, A = mods()["C"], mods()["A"]
    out: Dict[str, Any] = {}
    for name, n, s, tj, cols in (("4valent_2d", 4, 2, 0, None), ("6valent_5d", 6, 3, 0, None), ("6valent_2d", 6, 3, 0, [0, 1])):
        t = C.get_single_diamond_intertwiners(n, None, tj)
        v, _, _ = A._bulk_gq_orthonormalize(t, n, None, s)
        if cols is not None:
            v = v[:, cols]
        sw = A.summarize_erasure_sweep(v, n, (1, 2))
        out[name] = {
            "1edge_max_eps_KL": sw["erasures"]["1_edge"]["max_eps_KL"],
            "1edge_min_F_Petz": sw["erasures"]["1_edge"]["min_F_Petz"],
            "2edge_min_F_Petz": sw["erasures"]["2_edge"]["min_F_Petz"],
            "2edge_max_eps_KL": sw["erasures"]["2_edge"]["max_eps_KL"],
        }
    hp = A.summarize_erasure_sweep(A.build_happy_513_encoder(), 5, (1, 2))
    out["happy_513"] = {"1edge_min_F_Petz": hp["erasures"]["1_edge"]["min_F_Petz"], "2edge_min_F_Petz": hp["erasures"]["2_edge"]["min_F_Petz"]}
    out["note"] = "Distance-2 codes correct any single erasure (known location); exact 1-edge recovery at k = inf follows from SU(2) invariance (single-site marginals of singlets are I/2)."
    return out


# =============================================================================
# Probe 7. Spin-1 5-valent 2-edge 'optimum' 0.8613: optimiser convergence and chi = 3 Haar baseline
# =============================================================================


def probe_spin1_5valent_2edge_optimum() -> Dict[str, Any]:
    D = mods()["D"]
    t0 = time.time()
    t5 = D.get_spin1_intertwiners(5, None)
    v5, _ = D._polar_whiten_isometry(t5)
    v_w12, _ = D._find_optimal_subcode(v5, 5, d_sub=2, erase_size=2, chi=3, n_starts=4, seed=29)

    def min_f2(v: np.ndarray) -> float:
        return min(D.evaluate_erasure_qec_and_petz_chi(v, 5, list(c), chi=3)["F_Petz"] for c in itertools.combinations(range(5), 2))

    def sum_eps2(v: np.ndarray) -> float:
        return float(sum(D.evaluate_erasure_qec_and_petz_chi(v, 5, list(c), chi=3)["eps_KL"] ** 2 for c in itertools.combinations(range(5), 2)))

    f_w12 = min_f2(v_w12)
    loss_w12 = sum_eps2(v_w12)
    d_par, d_sub, n_legs, chi = v5.shape[1], 2, 5, 3
    combs = [list(c) for c in itertools.combinations(range(n_legs), 2)]
    kept_list = [[i for i in range(n_legs) if i not in c] for c in combs]

    def loss(x: np.ndarray) -> float:
        m = (x[: d_par * d_sub] + 1j * x[d_par * d_sub:]).reshape(d_par, d_sub)
        q, _ = np.linalg.qr(m)
        vc = v5 @ q
        ten = vc.reshape([chi] * n_legs + [d_sub])
        tot = 0.0
        for kept, comb in zip(kept_list, combs):
            vp = ten.transpose(kept + comb + [n_legs]).reshape(chi ** 3, chi ** 2, d_sub)
            rb = np.einsum("abi,aci->bc", vp, vp.conj()) / d_sub
            xm = vp.reshape(chi ** 3, chi ** 2 * d_sub) / math.sqrt(d_sub)
            tr_ra2 = float(np.sum(np.abs(xm.conj().T @ xm) ** 2))
            tot += max(0.0, d_sub * d_sub * tr_ra2 - d_sub * float(np.sum(np.abs(rb) ** 2)))
        return tot

    rng = np.random.default_rng(1307)
    n_starts, maxiter = (2, 300) if QUICK else (8, 800)
    best = (1e9, None)
    all_f = []
    for _ in range(n_starts):
        res = opt.minimize(loss, rng.normal(size=2 * d_par * d_sub), method="BFGS", options={"maxiter": maxiter, "gtol": 1e-10})
        m = (res.x[: d_par * d_sub] + 1j * res.x[d_par * d_sub:]).reshape(d_par, d_sub)
        q, _ = np.linalg.qr(m)
        f = min_f2(v5 @ q)
        all_f.append(f)
        if res.fun < best[0]:
            best = (float(res.fun), f)
    haar_f2 = []
    n_haar = 6 if QUICK else 24
    for _ in range(n_haar):
        z = rand_c(rng, 243, 2)
        q, _ = np.linalg.qr(z)
        haar_f2.append(min_f2(q))
    return {
        "claim": "Spin-1 5-valent optimal 2D (2-edge min F_Petz) 0.8613 ... Below HaPPY [[5,1,3]] (1.0000) due to SU(2) singlet constraint",
        "code_location": "exploratory/wave12_pillar4_qec_holography_and_mmi/module4d_spin1_higher_bond_and_jlms_phase.py:408-450 (BFGS maxiter=140), 718-724",
        "dim_Inv_V1_5": int(t5.shape[1]),
        "wave12_setting_min_F_2edge": f_w12,
        "wave12_setting_sum_eps2": loss_w12,
        "rerun_n_starts": n_starts,
        "rerun_maxiter": maxiter,
        "rerun_best_loss": best[0],
        "rerun_min_F_2edge_of_best_loss": best[1],
        "rerun_max_min_F_2edge_over_starts": max(all_f),
        "haar_chi3_5leg_d2_2edge_min_F_mean": float(np.mean(haar_f2)),
        "haar_chi3_5leg_d2_2edge_min_F_std": float(np.std(haar_f2)),
        "haar_n_trials": n_haar,
        "elapsed_s": time.time() - t0,
    }


# =============================================================================
# Probe 8. Spin-1 vs spin-1/2 at finite k: fusion-rule counts and the 'k >= 8' crossover
# =============================================================================


def _fusion_dim_inv(two_j_leg: int, n: int, k: int | None) -> int:
    """(N_j^n)_{00} with SU(2)_k truncated fusion rules (j1 + j2 + j3 <= k), or SU(2) for k=None."""
    max_tj = 4 * n if k is None else k
    dim = max_tj + 1
    nmat = np.zeros((dim, dim), dtype=np.int64)
    for a in range(dim):
        for c in range(dim):
            if (a + two_j_leg + c) % 2:
                continue
            if c < abs(a - two_j_leg) or c > a + two_j_leg:
                continue
            if k is not None and (a + two_j_leg + c) > 2 * k:
                continue
            nmat[a, c] = 1
    v = np.zeros(dim, dtype=np.int64)
    v[0] = 1
    for _ in range(n):
        v = v @ nmat
    return int(v[0])


def probe_spin1_vs_spinhalf_k_scan() -> Dict[str, Any]:
    C, D = mods()["C"], mods()["D"]
    ks: Tuple[int | None, ...] = (3, 4, 5, 6, 7, 8, 10, 12, 16, 32, None) if not QUICK else (4, 5, 6, 7, 8, None)
    # Reproduce Wave 12's random bulk draws exactly (module4d...py:558-567)
    rng = np.random.default_rng(20261202)
    rand_b1 = [((v := rng.normal(size=3) + 1j * rng.normal(size=3)) / la.norm(v)) for _ in range(12)]
    rand_b2 = [((v := rng.normal(size=3) + 1j * rng.normal(size=3)) / la.norm(v)) for _ in range(12)]
    rand_h1 = [((v := rng.normal(size=2) + 1j * rng.normal(size=2)) / la.norm(v)) for _ in range(12)]
    rand_h2 = [((v := rng.normal(size=2) + 1j * rng.normal(size=2)) / la.norm(v)) for _ in range(12)]
    hs = np.array([1.0, 1.0j]) / math.sqrt(2.0)
    rows = []
    for k in ks:
        row: Dict[str, Any] = {"k": k_lab(k)}
        try:
            t4 = D.get_spin1_intertwiners(4, k)
            t6n = D.get_spin1_intertwiners(6, k).shape[1]
            row["dim_Inv_V1_4_code"] = int(t4.shape[1])
            row["dim_Inv_V1_4_fusion_rules"] = _fusion_dim_inv(2, 4, k)
            row["dim_Inv_V1_6_code"] = int(t6n)
            row["dim_Inv_V1_6_fusion_rules"] = _fusion_dim_inv(2, 6, k)
            row["dim_Inv_Vhalf_6_code"] = int(C.get_single_diamond_intertwiners(6, k, 0).shape[1])
            row["dim_Inv_Vhalf_6_fusion_rules"] = _fusion_dim_inv(1, 6, k)
            cup1 = D.build_uq_spin1_cell(k)["cup1"]
            t4_ten = t4.reshape((3,) * 4 + (t4.shape[1],))
            if t4.shape[1] == 3:
                vopt = np.einsum("abcde,e->abcd", t4_ten, D.SPIN1_OPT_BULK_VEC)
                p1 = np.einsum("ijka,ab,blmn->ijklmn", vopt, cup1, vopt).reshape(729)
                p1, _, _ = D.apply_v1_gq_half_weight0(p1, 6, k)
                r1 = D._analyze_h2_6leg_state(p1 / la.norm(p1), 3, k)
                row["spin1_opt_RT_err"] = r1["mean_RT_rel_err_ln_chi"]
                row["spin1_opt_min_slack"] = r1["min_RT_minus_S_nats"]
                ens = []
                for b1, b2 in zip(rand_b1, rand_b2):
                    va = np.einsum("abcde,e->abcd", t4_ten, b1)
                    vb = np.einsum("abcde,e->abcd", t4_ten, b2)
                    pr, _, _ = D.apply_v1_gq_half_weight0(np.einsum("ijka,ab,blmn->ijklmn", va, cup1, vb).reshape(729), 6, k)
                    ens.append(D._analyze_h2_6leg_state(pr / la.norm(pr), 3, k))
                row["spin1_rand12_RT_err"] = float(np.mean([e["mean_RT_rel_err_ln_chi"] for e in ens]))
                row["spin1_rand12_MMI"] = float(np.mean([e["mmi_nonpos_fraction"] for e in ens]))
            else:
                row["spin1_note"] = "dim Inv(V_1^4) != 3 at this k; fixed 3-vector bulk state undefined"
            hc = C.build_uq_half_cell(k)
            v4h = C.get_single_diamond_intertwiners(4, k, 0).reshape(2, 2, 2, 2, 2)
            vh = np.einsum("abcde,e->abcd", v4h, hs)
            ph = np.einsum("ijka,ab,blmn->ijklmn", vh, hc["cup"], vh).reshape(64)
            ph, _, _ = C.apply_gq_half_on_weight(ph, 6, k, 3)
            rh = D._analyze_h2_6leg_state(ph / la.norm(ph), 2, k)
            row["spinhalf_HS_RT_err"] = rh["mean_RT_rel_err_ln_chi"]
            row["spinhalf_HS_min_slack"] = rh["min_RT_minus_S_nats"]
            ensh = []
            for b1, b2 in zip(rand_h1, rand_h2):
                va = np.einsum("abcde,e->abcd", v4h, b1)
                vb = np.einsum("abcde,e->abcd", v4h, b2)
                pr, _, _ = C.apply_gq_half_on_weight(np.einsum("ijka,ab,blmn->ijklmn", va, hc["cup"], vb).reshape(64), 6, k, 3)
                ensh.append(D._analyze_h2_6leg_state(pr / la.norm(pr), 2, k))
            row["spinhalf_rand12_RT_err"] = float(np.mean([e["mean_RT_rel_err_ln_chi"] for e in ensh]))
            row["spinhalf_rand12_MMI"] = float(np.mean([e["mmi_nonpos_fraction"] for e in ensh]))
            if "spin1_opt_RT_err" in row:
                row["spin1_opt_beats_spinhalf_HS"] = bool(row["spin1_opt_RT_err"] < row["spinhalf_HS_RT_err"])
        except Exception as exc:  # noqa: BLE001
            row["error"] = f"{type(exc).__name__}: {exc}"
        rows.append(row)
    fin = [r for r in rows if r["k"] != "inf" and "spin1_opt_beats_spinhalf_HS" in r]
    first_win = None
    for r in fin:
        later = [x for x in fin if int(x["k"]) >= int(r["k"])]
        if all(x["spin1_opt_beats_spinhalf_HS"] for x in later):
            first_win = int(r["k"])
            break
    return {
        "claim": "spin-1 sits at 2 j_max = k when k = 4 (... slack -0.0783 nats) before overtaking j = 1/2 at k >= 8 (6.14% -> 4.92%)",
        "code_location": "exploratory/wave12_pillar4_qec_holography_and_mmi/module4d_spin1_higher_bond_and_jlms_phase.py:193-242 (fusion truncation line 213), 618-659",
        "rows": rows,
        "smallest_k_from_which_spin1_opt_always_beats_spinhalf": first_win,
        "fusion_dim_mismatches": [r for r in rows if r.get("dim_Inv_V1_4_code") is not None and (
            r["dim_Inv_V1_4_code"] != r["dim_Inv_V1_4_fusion_rules"] or r["dim_Inv_V1_6_code"] != r["dim_Inv_V1_6_fusion_rules"]
            or r["dim_Inv_Vhalf_6_code"] != r["dim_Inv_Vhalf_6_fusion_rules"])],
    }


# =============================================================================
# Probe 9. Seed robustness of the '40% generic-bulk RT reduction' and MMI lift (k = inf)
# =============================================================================


def probe_spin1_rt_reduction_seed_robustness() -> Dict[str, Any]:
    C, D = mods()["C"], mods()["D"]
    k = None
    t4 = D.get_spin1_intertwiners(4, k)
    t4_ten = t4.reshape(3, 3, 3, 3, 3)
    cup1 = D.build_uq_spin1_cell(k)["cup1"]
    hc = C.build_uq_half_cell(k)
    v4h = C.get_single_diamond_intertwiners(4, k, 0).reshape(2, 2, 2, 2, 2)

    def one_j1(rng: np.random.Generator) -> Dict[str, float]:
        b1 = rand_c(rng, 3); b1 /= la.norm(b1)
        b2 = rand_c(rng, 3); b2 /= la.norm(b2)
        va = np.einsum("abcde,e->abcd", t4_ten, b1)
        vb = np.einsum("abcde,e->abcd", t4_ten, b2)
        pr, _, _ = D.apply_v1_gq_half_weight0(np.einsum("ijka,ab,blmn->ijklmn", va, cup1, vb).reshape(729), 6, k)
        return D._analyze_h2_6leg_state(pr / la.norm(pr), 3, k)

    def one_jh(rng: np.random.Generator) -> Dict[str, float]:
        b1 = rand_c(rng, 2); b1 /= la.norm(b1)
        b2 = rand_c(rng, 2); b2 /= la.norm(b2)
        va = np.einsum("abcde,e->abcd", v4h, b1)
        vb = np.einsum("abcde,e->abcd", v4h, b2)
        pr, _, _ = C.apply_gq_half_on_weight(np.einsum("ijka,ab,blmn->ijklmn", va, hc["cup"], vb).reshape(64), 6, k, 3)
        return D._analyze_h2_6leg_state(pr / la.norm(pr), 2, k)

    n_seeds = 8 if QUICK else 40
    reductions, lifts, j1m, jhm = [], [], [], []
    for sd in range(n_seeds):
        rng = np.random.default_rng(5000 + sd)
        e1 = [one_j1(rng) for _ in range(12)]
        eh = [one_jh(rng) for _ in range(12)]
        a = float(np.mean([e["mean_RT_rel_err_ln_chi"] for e in e1]))
        b = float(np.mean([e["mean_RT_rel_err_ln_chi"] for e in eh]))
        j1m.append(a); jhm.append(b)
        reductions.append(1.0 - a / b)
        lifts.append(float(np.mean([e["mmi_nonpos_fraction"] for e in e1]) - np.mean([e["mmi_nonpos_fraction"] for e in eh])))
    n_big = 48 if QUICK else 300
    rng = np.random.default_rng(7777)
    big1 = [one_j1(rng) for _ in range(n_big)]
    bigh = [one_jh(rng) for _ in range(n_big)]
    m1 = float(np.mean([e["mean_RT_rel_err_ln_chi"] for e in big1]))
    mh = float(np.mean([e["mean_RT_rel_err_ln_chi"] for e in bigh]))
    s1 = float(np.std([e["mean_RT_rel_err_ln_chi"] for e in big1]) / math.sqrt(n_big))
    sh = float(np.std([e["mean_RT_rel_err_ln_chi"] for e in bigh]) / math.sqrt(n_big))
    e1 = np.array([e["mean_RT_rel_err_ln_chi"] for e in big1])
    eh = np.array([e["mean_RT_rel_err_ln_chi"] for e in bigh])
    tail = {
        "spin1_median_RT_err": float(np.median(e1)),
        "spinhalf_median_RT_err": float(np.median(eh)),
        "median_based_reduction": float(1.0 - np.median(e1) / np.median(eh)),
        "spin1_max_state_RT_err": float(e1.max()),
        "spinhalf_max_state_RT_err": float(eh.max()),
        "spinhalf_frac_states_RT_err_gt_1": float(np.mean(eh > 1.0)),
        "spin1_frac_states_RT_err_gt_1": float(np.mean(e1 > 1.0)),
        "spinhalf_mean_without_top_2pct": float(np.mean(np.sort(eh)[: int(0.98 * len(eh))])),
        "spin1_mean_without_top_2pct": float(np.mean(np.sort(e1)[: int(0.98 * len(e1))])),
        "spinhalf_min_single_site_or_cut_entropy_note": "relative error |S - mc ln chi| / S divides by S > 1e-12; near-product bulk draws make it unbounded",
    }
    return {
        **tail,
        "claim": "j = 1 reduces generic-bulk RT error by 40% (0.2989 -> 0.1803 at k -> inf), raises generic-bulk MMI (88.5% -> 95.9%) [12 random trials, one seed]",
        "code_location": "exploratory/wave12_pillar4_qec_holography_and_mmi/module4d_spin1_higher_bond_and_jlms_phase.py:563-567, 626-659",
        "n_seeds": n_seeds,
        "trials_per_seed": 12,
        "reduction_min": min(reductions),
        "reduction_max": max(reductions),
        "reduction_median": float(np.median(reductions)),
        "reduction_p10": float(np.percentile(reductions, 10)),
        "reduction_p90": float(np.percentile(reductions, 90)),
        "spinhalf_mean_RT_err_seed_range": [min(jhm), max(jhm)],
        "spin1_mean_RT_err_seed_range": [min(j1m), max(j1m)],
        "mmi_lift_min": min(lifts),
        "mmi_lift_max": max(lifts),
        "large_sample_n": n_big,
        "large_sample_spin1_mean_RT_err": m1,
        "large_sample_spin1_sem": s1,
        "large_sample_spinhalf_mean_RT_err": mh,
        "large_sample_spinhalf_sem": sh,
        "large_sample_reduction": 1.0 - m1 / mh,
        "large_sample_spin1_MMI": float(np.mean([e["mmi_nonpos_fraction"] for e in big1])),
        "large_sample_spinhalf_MMI": float(np.mean([e["mmi_nonpos_fraction"] for e in bigh])),
    }


# =============================================================================
# Probe 10. Curvature vs topology controls (rings C_n, paths, grids) for RT error, MMI, rank
# =============================================================================


def _vertex_tensors(n: int, k: int | None, bvecs: Sequence[np.ndarray]) -> List[np.ndarray]:
    C = mods()["C"]
    v4 = C.get_single_diamond_intertwiners(4, k, 0).reshape(2, 2, 2, 2, 2)
    return [np.einsum("abcde,e->abcd", v4, bvecs[i % len(bvecs)]) for i in range(n)]


def _planar_chain(vt: Sequence[np.ndarray], cup: np.ndarray) -> np.ndarray:
    cur = vt[0]
    for v in vt[1:]:
        cur = np.tensordot(cur, cup, axes=([cur.ndim - 1], [0]))
        cur = np.tensordot(cur, v, axes=([cur.ndim - 1], [0]))
    return cur


def planar_ring_state(n: int, k: int | None, bvecs: Sequence[np.ndarray]) -> Tuple[np.ndarray, int, List[int]]:
    """C_n ring of 4-valent vertices exactly as Wave 12 builds R2_sq2x2 (planar chain closed with cup . K^{-2})."""
    C = mods()["C"]
    hc = C.build_uq_half_cell(k)
    cur = _planar_chain(_vertex_tensors(n, k, bvecs), hc["cup"])
    m = hc["cup"] @ hc["K_inv2"]
    psi = np.einsum("ha,a...h->...", m, cur).reshape(-1)
    nb = 2 * n
    attach = [i // 2 for i in range(nb)]
    return psi, nb, attach


def planar_path_state(n: int, k: int | None, bvecs: Sequence[np.ndarray]) -> Tuple[np.ndarray, int, List[int]]:
    C = mods()["C"]
    hc = C.build_uq_half_cell(k)
    cur = _planar_chain(_vertex_tensors(n, k, bvecs), hc["cup"]).reshape(-1)
    nb = 2 * n + 2
    attach = [0, 0, 0] + [1 + (i // 2) for i in range(2 * (n - 2))] + [n - 1, n - 1, n - 1]
    return cur, nb, attach


def _whiten_state(psi: np.ndarray, nb: int, k: int | None) -> np.ndarray:
    C = mods()["C"]
    if k is not None:
        psi, _, _ = C.apply_gq_half_on_weight(psi, nb, k, nb // 2)
    return psi / np.linalg.norm(psi)


def _i3_values(psi: np.ndarray, n_b: int) -> np.ndarray:
    """Same tripartition enumeration as module4b (exhaustive for n_b <= 8, 1500 rng(777) samples above)."""
    B = mods()["B"]
    s_arr = B._all_subset_entropies(psi, n_b)
    full = (1 << n_b) - 1
    vals = []
    if n_b <= 8:
        for m_a in range(1, full):
            rem_ab = full ^ m_a
            m_b = rem_ab
            while m_b > 0:
                if m_b > m_a:
                    rem_abc = rem_ab ^ m_b
                    m_c = rem_abc
                    while m_c > 0:
                        if m_c != rem_abc and m_c > m_b:
                            vals.append(s_arr[m_a] + s_arr[m_b] + s_arr[m_c] - s_arr[m_a | m_b] - s_arr[m_b | m_c] - s_arr[m_a | m_c] + s_arr[m_a | m_b | m_c])
                        m_c = (m_c - 1) & rem_abc
                m_b = (m_b - 1) & rem_ab
    else:
        rng_s = np.random.default_rng(777)
        for _ in range(1500):
            perm = rng_s.permutation(n_b)
            cuts = sorted(rng_s.choice(range(1, n_b), size=3, replace=False))
            m_a = sum(1 << int(perm[i]) for i in range(0, cuts[0]))
            m_b = sum(1 << int(perm[i]) for i in range(cuts[0], cuts[1]))
            m_c = sum(1 << int(perm[i]) for i in range(cuts[1], cuts[2]))
            vals.append(s_arr[m_a] + s_arr[m_b] + s_arr[m_c] - s_arr[m_a | m_b] - s_arr[m_b | m_c] - s_arr[m_a | m_c] + s_arr[m_a | m_b | m_c])
    return np.array(vals, dtype=float)


def _graph_metrics(psi: np.ndarray, nb: int, nv: int, int_edges: Sequence[Tuple[int, int]], attach: Sequence[int], k: int | None) -> Dict[str, Any]:
    B = mods()["B"]
    m = B.analyze_boundary_state(psi, nb, nv, int_edges, attach, k, True)
    i3 = _i3_values(psi, nb)
    return {
        "n_boundary_legs": nb,
        "n_vertices": nv,
        "n_internal_edges": len(int_edges),
        "independent_cycles": len(int_edges) - nv + 1,
        "boundary_per_vertex": nb / nv,
        "mean_RT_rel_err": m["rt_accuracy"]["mean_rel_err_ln2"],
        "min_RT_minus_S": m["rt_accuracy"]["min_RT_minus_S_ln2"],
        "mmi_frac_tol_1e-12": float(np.mean(i3 <= 1e-12)),
        "mmi_frac_tol_1e-3": float(np.mean(i3 <= 1e-3)),
        "mmi_frac_tol_5e-3": float(np.mean(i3 <= 5e-3)),
        "max_I3": float(np.max(i3)),
    }


def _ring_encoder_rank(n: int, k: int | None) -> Tuple[int, int]:
    cols = []
    e = [np.array([1.0, 0.0], dtype=np.complex128), np.array([0.0, 1.0], dtype=np.complex128)]
    for bits in itertools.product((0, 1), repeat=n):
        psi, nb, _ = planar_ring_state(n, k, [e[b] for b in bits])
        if k is not None:
            psi, _, _ = mods()["C"].apply_gq_half_on_weight(psi, nb, k, nb // 2)
        cols.append(psi)
    sv = la.svdvals(np.column_stack(cols))
    return int(np.sum(sv > 1e-8 * sv[0])), 2 ** n


def probe_curvature_topology_controls() -> Dict[str, Any]:
    B = mods()["B"]
    hs = [np.array([1.0, 1.0j]) / math.sqrt(2.0)]
    ks: Tuple[int | None, ...] = (None, 8, 4) if not QUICK else (None, 4)
    out: Dict[str, Any] = {"by_k": {}}
    for k in ks:
        res: Dict[str, Any] = {}
        for n in (3, 4, 5) + ((6,) if (k is None and not QUICK) else ()):
            psi, nb, att = planar_ring_state(n, k, hs)
            psi = _whiten_state(psi, nb, k)
            res[f"ring_C{n}"] = _graph_metrics(psi, nb, n, [(i, (i + 1) % n) for i in range(n)], att, k)
        for n in (3, 4):
            psi, nb, att = planar_path_state(n, k, hs)
            psi = _whiten_state(psi, nb, k)
            res[f"path_P{n}"] = _graph_metrics(psi, nb, n, [(i, i + 1) for i in range(n - 1)], att, k)
        st = B.build_curvature_states(k)
        for g in ("H2_tree3_8leg", "H2_tree4_10leg", "R2_sq2x2_8leg", "S2_cube8_8leg", "S2_cap6_8v"):
            sp = st[g]
            res["wave12_" + g] = _graph_metrics(sp["psi"], sp["n_b"], sp["n_v"], sp["int_edges"], sp["ext_attach"], k)
        if k is None:
            # Flat 2x3 grid (R^2 patch with 2 cycles, 6 vertices, 10 legs), braided contraction (exact at q = 1)
            hc = mods()["C"].build_uq_half_cell(None)
            vt = _vertex_tensors(6, None, hs)
            # vertex v = (r, c), r in {0,1}, c in {0,1,2}; legs 0:left 1:right 2:up 3:down
            vid = {(r, c): 3 * r + c for r in range(2) for c in range(3)}
            edges = []
            for r in range(2):
                for c in range(2):
                    edges.append(((vid[(r, c)], 1), (vid[(r, c + 1)], 0)))
            for c in range(3):
                edges.append(((vid[(0, c)], 3), (vid[(1, c)], 2)))
            psi, tags = B._contract_uq_network_braided(vt, edges, hc["cup"], hc["R_pair"])
            int_e = [(a, b) for (a, _), (b, _) in edges]
            res["flat_grid_2x3"] = _graph_metrics(psi / np.linalg.norm(psi), len(tags), 6, int_e, [t[0] for t in tags], None)
        out["by_k"][k_lab(k)] = res
    # Encoder ranks of single rings vs dim Inv (Catalan numbers 5, 14, 42)
    ranks = {}
    for n in (3, 4, 5):
        for k in ((None, 4) if not QUICK else (None,)):
            r, full = _ring_encoder_rank(n, k)
            ranks[f"C{n}_k{k_lab(k)}"] = {"rank": r, "bulk_dim": full, "dim_Inv_boundary": _fusion_dim_inv(1, 2 * n, k)}
    out["ring_encoder_ranks"] = ranks
    # Wave 12's own JSON: MMI does not separate H^2 from S^2
    w12 = json.loads((W12 / "module4b_results.json").read_text())
    mm = {}
    for rec in w12["k_sweep"]:
        g = rec["geometries"]
        mm[rec["k"]] = {name: g[name]["all_tripartitions"]["mmi_nonpos_fraction"] for name in g}
    out["wave12_json_mmi_fraction_by_k"] = mm
    rt = out["by_k"]["inf"]
    xs = [v["boundary_per_vertex"] for v in rt.values()]
    ys = [v["mean_RT_rel_err"] for v in rt.values()]
    out["kinf_corr_RT_err_vs_boundary_per_vertex"] = float(np.corrcoef(xs, ys)[0, 1])
    return out


# =============================================================================
# Probe 11. Goldilocks window and (beta dE)^2/(k_cl-1) collapse are fixed by the clock model
# =============================================================================


def _eta_exact(bde: float, kcl: float) -> float:
    import mpmath as mp

    mp.mp.dps = 30
    a = mp.mpf(bde)
    kk = mp.mpf(kcl)
    f = lambda x: mp.e ** (-x) * (x * (x + a)) ** (kk / 2)  # noqa: E731
    val = mp.quad(f, [0, 1, 10, 50, 200, mp.inf]) * mp.e ** (-a / 2) / mp.gamma(kk + 1)
    return float(val)


def probe_jlms_goldilocks_by_construction() -> Dict[str, Any]:
    d4 = json.loads((W12 / "module4d_results.json").read_text())["jlms_2d_phase_diagram"]
    sections = {s["k"]: s for s in d4["k_sections"]}
    out: Dict[str, Any] = {"per_k": {}}
    thresholds_delta = (0.005, 0.01, 0.02)
    thresholds_f = (0.98, 0.99, 0.995)
    for kname, sec in sections.items():
        g = sec["grid"]
        f_pred = [(1.0 + r["coherence_damping_eta"] ** 2) / 2.0 for r in g]
        dev_f = max(abs(fp - r["F_Petz_dressed"]) for fp, r in zip(f_pred, g))
        dev_da = max(abs(r["D_A_012"] - r["D_clock_marginal"]) / r["D_clock_marginal"] for r in g)
        bulk_only_delta = [abs(r["D_II1"] - r["D_clock_marginal"]) / r["D_II1"] for r in g]
        count_bulk_only = sum(1 for d, fp in zip(bulk_only_delta, f_pred) if d < 0.01 and fp >= 0.99)
        grid_counts = {}
        for td in thresholds_delta:
            for tf in thresholds_f:
                grid_counts[f"delta<{td}_F>={tf}"] = sum(1 for r in g if r["delta_JLMS_vs_II1"] < td and r["F_Petz_dressed"] >= tf)
        out["per_k"][kname] = {
            "n_points": len(g),
            "wave12_goldilocks_count": sec["goldilocks_count"],
            "max_abs_F_minus_(1+eta^2)/2": dev_f,
            "max_rel_D_A_minus_D_clock_marginal": dev_da,
            "count_from_bulk_clock_quantities_only": count_bulk_only,
            "threshold_grid_counts": grid_counts,
            "count_range_over_threshold_grid": [min(grid_counts.values()), max(grid_counts.values())],
        }
    # Exact eta by mpmath vs quadrature, and the small-shift limit of (1-eta)/x
    inf_rows = sections["inf"]["grid"]
    n_check = 12 if QUICK else len(inf_rows)
    eta_dev = []
    for r in inf_rows[:: max(1, len(inf_rows) // n_check)]:
        eta_dev.append(abs(_eta_exact(r["beta_dE"], r["k_clock"]) - r["coherence_damping_eta"]))
    small_shift = {}
    for kcl in (4.0, 16.0, 64.0):
        bde = 1e-3
        e = _eta_exact(bde, kcl)
        small_shift[str(kcl)] = (1.0 - e) / (bde ** 2 / (kcl - 1.0))
    # Fit robustness on the 19 'asymptotic' points and alternatives
    def sel(rows: Sequence[Dict[str, Any]], xmax: float, kmin: float) -> List[Dict[str, Any]]:
        return [r for r in rows if r["k_clock"] >= kmin and r["k_clock"] > 1.0 and (r["beta_dE"] ** 2 / (r["k_clock"] - 1.0)) <= xmax]

    def ratio_stats(rows: Sequence[Dict[str, Any]], key: Callable[[Dict[str, Any]], float]) -> Dict[str, float]:
        rat = np.array([key(r) / (r["beta_dE"] ** 2 / (r["k_clock"] - 1.0)) for r in rows])
        loo = [float(np.mean(np.delete(rat, i))) for i in range(len(rat))]
        y = np.log([key(r) for r in rows])
        x = np.log([r["beta_dE"] ** 2 / (r["k_clock"] - 1.0) for r in rows])
        c = float(np.mean(y - x))
        ss_res = float(np.sum((y - x - c) ** 2))
        ss_tot = float(np.sum((y - np.mean(y)) ** 2))
        slope = float(np.polyfit(x, y, 1)[0])
        return {"n": len(rows), "mean_ratio": float(np.mean(rat)), "std_ratio": float(np.std(rat)), "loo_min": min(loo), "loo_max": max(loo),
                "min_ratio": float(rat.min()), "max_ratio": float(rat.max()), "r2_fixed_unit_slope_collapse": 1.0 - ss_res / ss_tot, "free_loglog_slope": slope}

    fits = {}
    for label, xmax, kmin in (("wave12_19pt(x<=0.65,kcl>=4)", 0.65, 4.0), ("x<=0.3", 0.3, 4.0), ("x<=2,kcl>=4", 2.0, 4.0), ("all_kcl>=2", 1e9, 2.0)):
        rows = sel(inf_rows, xmax, kmin)
        fits[label] = {
            "one_minus_eta": ratio_stats(rows, lambda r: 1.0 - r["coherence_damping_eta"]),
            "one_minus_F": ratio_stats(rows, lambda r: 1.0 - r["F_Petz_dressed"]),
        }
    out["eta_quadrature_vs_mpmath_max_abs_dev"] = max(eta_dev)
    out["eta_points_checked"] = len(eta_dev)
    out["small_shift_limit_(1-eta)/x_at_betadE=1e-3"] = small_shift
    out["n_points_with_kcl_eq_1_where_x_undefined"] = sum(1 for r in inf_rows if r["k_clock"] == 1.0)
    out["collapse_fits"] = fits
    out["wave12_scaling_fits"] = d4["scaling_fits"]
    out["claim"] = ("collapses 1 - eta and 1 - F_Petz across 35 (beta, k_cl) grid points onto (beta*Delta_E)^2/(k_cl - 1) "
                    "(R^2 = 0.9989, slope 0.1236 matching Fisher 1/8 = 0.125), picking a 12/35-point Goldilocks window")
    out["code_location"] = "exploratory/wave12_pillar4_qec_holography_and_mmi/module4d_spin1_higher_bond_and_jlms_phase.py:985-1062; module4c...py:44-53, 144-151"
    return out


# =============================================================================
# Probe 12. Convergence-exponent claims (eps_KL ~ (k+2)^-3.3..-3.6; 'O(k^-3.5)' outside-wedge locality)
# =============================================================================


def probe_convergence_exponents() -> Dict[str, Any]:
    a = json.loads((W12 / "module4a_results.json").read_text())
    c = json.loads((W12 / "module4c_results.json").read_text())
    fin = [r for r in a["k_sweep"] if r["k"] != "inf"]
    ks = [int(r["k"]) for r in fin]

    def pairwise(vals: Sequence[float]) -> List[float]:
        return [float(-math.log(vals[i + 1] / vals[i]) / math.log((ks[i + 1] + 2.0) / (ks[i] + 2.0))) for i in range(len(vals) - 1)]

    series = {
        "single_4v_1edge_eps_KL": [r["single_4valent"]["erasures"]["1_edge"]["max_eps_KL"] for r in fin],
        "single_6v_1edge_eps_KL": [r["single_6valent_5d"]["erasures"]["1_edge"]["max_eps_KL"] for r in fin],
        "multi_2d_q0_345_eps_KL": [r["multi_2d_6leg_q0_wedge"]["erase_complement_diamond_345"]["eps_KL"] for r in fin],
    }
    out: Dict[str, Any] = {"eps_series": {}}
    for name, vals in series.items():
        out["eps_series"][name] = {"global_fit_exponent_in_1_over_(k+2)": loglog_slope(ks, vals), "pairwise_local_exponents": pairwise(vals)}
    recs = [r for r in c["records"] if r["k"] != "inf"]
    kc = [int(r["k"]) for r in recs]
    dout = [r["clock_sweep"][0]["pairs"]["coherent_excited"]["subregions"]["outside_wedge_Ap_345"]["D_boundary_dressed"] for r in recs]
    xk = np.log(np.array([k + 2.0 for k in kc]))
    slope = float(np.polyfit(xk, np.log(dout), 1)[0])
    out["outside_wedge_D_out_k_values"] = kc
    out["outside_wedge_D_out"] = dout
    out["outside_wedge_D_out_fit_exponent_in_(k+2)"] = slope
    out["outside_wedge_D_out_pairwise_exponents"] = [float(math.log(dout[i + 1] / dout[i]) / math.log((kc[i + 1] + 2.0) / (kc[i] + 2.0))) for i in range(len(dout) - 1)]
    out["claim_synthesis"] = "O(k^{-3.5}) outside-wedge cutoff locality; eps_KL ~ (k+2)^{-3.3..-3.6}"
    return out


# =============================================================================
# Probe 13. Lean: compile original (scratch copy), print axioms, and compile vacuity checks
# =============================================================================

LEAN_VACUITY_SRC = r"""/-
  Wave 13 cross-family audit, Pillar 4: Lean vacuity checks (pure core, no Mathlib).
  Each example restates a Wave 12 Pillar 4 theorem conclusion from strictly weaker or
  physics-free hypotheses, showing what the formal statement does (and does not) contain.
-/
namespace AuditP4

-- (T3) knill_laflamme_erasure_unitary_recovery_witness: the only Int solutions of
-- w0*w0 + w1*w1 = 1 are the four unit vectors, so the 'recovery' is E = +-I or 0.
-- The statement contains no code, no Kraus operators K_b and no Petz map; with E0 = I, E1 = 0
-- it is the identity channel acting on rho. Check the finite solution set by decide:
example : ∀ w0 w1 : Fin 5, ((w0.val : Int) - 2) * ((w0.val : Int) - 2) + ((w1.val : Int) - 2) * ((w1.val : Int) - 2) = 1 →
    ((w0.val = 2) ∨ (w1.val = 2)) := by decide

-- (T4) jlms_data_processing_monotonicity_gap holds without its hypothesis h_d1_nn and for any
-- integers: DPI is assumed through the gap equations, not derived from relative entropy.
theorem jlms_gap_without_h_d1_nn
    (D_bare D_II1_1 D_A_1 D_II1_2 D_A_2 d_clk_1 d_uv_1 d_clk_2 d_uv_2 D_Ap : Int)
    (h_nonneg : 0 ≤ D_A_1)
    (h_g1 : D_II1_1 + d_clk_1 = D_bare ∧ D_A_1 + d_uv_1 = D_II1_1)
    (h_g2 : D_II1_2 + d_clk_2 = D_bare ∧ D_A_2 + d_uv_2 = D_II1_2)
    (h_d2_nn : 0 ≤ d_clk_2 ∧ 0 ≤ d_uv_2)
    (h_tighten : d_clk_2 ≤ d_clk_1 ∧ d_uv_2 ≤ d_uv_1)
    (h_out_zero : D_Ap = 0) :
    (D_bare - D_A_1 = d_clk_1 + d_uv_1) ∧ (D_A_1 ≤ D_A_2 ∧ D_A_2 ≤ D_bare) ∧ (D_Ap ≤ D_A_1) := by
  omega

-- (T5) hyperbolic_vs_spherical_boundary_capacity_bound is Euler-type leg counting N_b = 4V - 2E.
-- A {3,4} triangle face (spherical octahedron), a {4,4} square (flat) and a {5,4} pentagon
-- (hyperbolic) ring all satisfy E = V, so the theorem labels all three 'flat single-loop ring':
example : (4 * (3 : Int) - 2 * 3 = 2 * 3) ∧ (4 * (4 : Int) - 2 * 4 = 2 * 4) ∧ (4 * (5 : Int) - 2 * 5 = 2 * 5) := by decide
-- A 3-vertex path graph (Wave 12 'H^2 3-diamond tree') is the tree case E = V - 1:
example : 4 * (3 : Int) - 2 * 2 = 2 * 3 + 2 := by decide

-- (T6) spin1_higher_bond_capacity_and_mmi_gain: 'RT gain' and 'Goldilocks' conjuncts are the
-- hypotheses restated (no spin-1 or entropy content):
example (r_half r_spin1 δ : Int) (h : r_spin1 + δ = r_half ∧ 0 ≤ δ) : r_spin1 ≤ r_half := by omega
example (d_clk d_uv eps : Int) (h1 : 0 ≤ d_clk ∧ 2 * d_clk ≤ eps) (h2 : 0 ≤ d_uv ∧ 2 * d_uv ≤ eps) :
    d_clk + d_uv ≤ eps := by omega

-- (T1) rt_cut_submodularity_implies_mmi_nonpos takes S_A <= cut(U_A) etc. as hypotheses: the
-- boundary conditions of the re-glued regions are assumed, and the S's are free integers, so it
-- constrains only graph min-cut entropies, not the numerically computed spin-network states.
example (S_A S_B S_C S_AB S_BC S_AC S_ABC cA cB cC cABC : Int)
    (hsum : cA + cB + cC + cABC ≤ S_AB + S_BC + S_AC)
    (hA : S_A ≤ cA) (hB : S_B ≤ cB) (hC : S_C ≤ cC) (hABC : S_ABC ≤ cABC) :
    S_A + S_B + S_C - S_AB - S_BC - S_AC + S_ABC ≤ 0 := by omega

end AuditP4

#print axioms AuditP4.jlms_gap_without_h_d1_nn
"""


def probe_lean_vacuity() -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    LEAN_VAC.write_text(LEAN_VACUITY_SRC, encoding="utf-8")
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    if not LEAN_BIN.exists():
        return {"error": f"lean binary missing at {LEAN_BIN}"}
    tmp = Path(tempfile.mkdtemp(prefix="p4lean_"))
    try:
        orig = tmp / "orig_copy.lean"
        shutil.copy(W12 / "wave12_pillar4_qec_holography_theorems.lean", orig)
        t0 = time.time()
        p1 = subprocess.run([str(LEAN_BIN), str(orig)], capture_output=True, text=True, env=env, check=False)
        out["original_exit_code"] = p1.returncode
        out["original_elapsed_s"] = time.time() - t0
        ax_lines = [ln for ln in p1.stdout.splitlines() if "axiom" in ln]
        out["original_axiom_lines"] = ax_lines
        out["original_uses_sorryAx"] = "sorryAx" in p1.stdout + p1.stderr
        out["original_warnings"] = "warning" in (p1.stdout + p1.stderr).lower()
        p2 = subprocess.run([str(LEAN_BIN), str(LEAN_VAC)], capture_output=True, text=True, env=env, check=False)
        out["vacuity_file"] = LEAN_VAC.name
        out["vacuity_exit_code"] = p2.returncode
        out["vacuity_stdout"] = (p2.stdout + p2.stderr).strip()[:2000]
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    src = (W12 / "wave12_pillar4_qec_holography_theorems.lean").read_text()
    i0 = src.index("theorem knill_laflamme_erasure_unitary_recovery_witness")
    stmt = src[i0: src.index(":= by", i0)]
    out["kl_theorem_statement"] = " ".join(stmt.split())
    out["kl_theorem_statement_mentions_code_kraus_or_petz"] = any(t in stmt for t in ("Kraus", "Petz", "K0", "K1", "R0", "R1", "erase", "code"))
    out["jlms_theorem_has_unused_hypothesis_marker"] = "have _unused := h_d1_nn" in src
    out["lean_uses_real_or_float_types"] = any(tok in src for tok in ("Real", "ℝ", "Float"))
    out["lean_n_theorems_ending_in_decide_or_omega_only"] = src.count("omega") + src.count("decide")
    return out


# =============================================================================
# Probe 14. Run the Wave 12 pytest suite read-only (full mode only)
# =============================================================================


def probe_wave12_tests_readonly() -> Dict[str, Any]:
    if QUICK:
        return {"skipped": "quick mode"}
    before = git_status_lines()
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["ELAN_OFFLINE"] = "1"
    t0 = time.time()
    p = subprocess.run(
        [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", str(W12 / "test_wave12_pillar4.py")],
        capture_output=True, text=True, env=env, cwd=str(W12), check=False,
    )
    after = git_status_lines()
    tail = [ln for ln in p.stdout.splitlines() if ln.strip()][-3:]
    return {
        "exit_code": p.returncode,
        "summary_tail": tail,
        "elapsed_s": time.time() - t0,
        "git_status_unchanged": before == after,
        "foreign_changes_after": foreign_changes(after),
    }


# =============================================================================
# Driver
# =============================================================================

PROBES: List[Tuple[str, Callable[[], Dict[str, Any]], str, str]] = [
    ("gq_inverse_gram_circularity", probe_gq_inverse_gram_circularity,
     "Test whether G_q is independent quantum-group data or the inverse Gram of the code's own basis",
     "Highest-priority circularity check on the isometry headline"),
    ("isometry_forced_by_polar_step", probe_isometry_forced_by_polar_step,
     "Push random vertex tensors through the identical glue + G_q + polar pipeline",
     "Decisive control for 'G_q restores exact isometry'"),
    ("petz_cptp_tautology_and_independent_fidelity", probe_petz_cptp_tautology_and_independent_fidelity,
     "Feed garbage maps to the Petz routine; recompute F_Petz with an independent Petz map",
     "Decide whether CPTP <= 7.93e-15 is evidence and whether F_Petz is computed correctly"),
    ("euclidean_vs_gq_whitening", probe_euclidean_vs_gq_whitening,
     "Compare G_q whitening with a fair Euclidean-polar control instead of the raw unnormalised map",
     "Check whether the 13x..17x negative control is a strawman"),
    ("multiplicity_metric_convention", probe_multiplicity_metric_convention,
     "Recompute finite-k QEC metrics under alternative U_q-invariant positive inner products",
     "Test whether finite-k eps_KL/F_Petz and exponents are convention-independent"),
    ("whitened_code_uq_invariance", probe_whitened_code_uq_invariance,
     "Measure U_q singlet invariance of the codes actually analysed (after G_q + polar)",
     "Invariance < 1e-14 was reported for the raw algebraic tensors only"),
    ("kinf_singlet_code_distance", probe_kinf_singlet_code_distance,
     "Recompute k = inf 1-edge and 2-edge erasure recovery of singlet codes",
     "Check the distance-2 vs exact 1-erasure recovery logic"),
    ("spin1_5valent_2edge_optimum", probe_spin1_5valent_2edge_optimum,
     "Re-optimise the spin-1 5-valent 2-edge subcode with more starts/iterations and a chi = 3 Haar baseline",
     "Check whether 0.8613 is a converged optimum and the HaPPY comparison is apples-to-apples"),
    ("spin1_vs_spinhalf_k_scan", probe_spin1_vs_spinhalf_k_scan,
     "Scan k = 3..32, inf for fusion counts and spin-1 vs spin-1/2 RT error",
     "Test the 'overtakes at k >= 8' threshold for sampling artefacts"),
    ("spin1_rt_reduction_seed_robustness", probe_spin1_rt_reduction_seed_robustness,
     "Repeat the 12-trial generic-bulk ensemble over many seeds plus a large sample",
     "Test robustness of the 40% RT reduction and MMI lift"),
    ("curvature_topology_controls", probe_curvature_topology_controls,
     "Add ring C3..C6, path, and flat-grid controls; tolerance-sweep MMI; ring encoder ranks",
     "Separate curvature from topology/boundary-per-vertex confounds"),
    ("jlms_goldilocks_by_construction", probe_jlms_goldilocks_by_construction,
     "Check F = (1+eta^2)/2 and D_A = D_clock_marginal at k = inf; exact eta; fit/threshold robustness",
     "Test whether the collapse, 1/8 slope and Goldilocks window are built in"),
    ("convergence_exponents", probe_convergence_exponents,
     "Recompute local exponents for eps_KL and outside-wedge D_out from Wave 12 JSON",
     "Check the (k+2)^-3.3..-3.6 and O(k^-3.5) claims"),
    ("lean_vacuity", probe_lean_vacuity,
     "Compile original Lean (scratch copy) and vacuity restatements",
     "Judge whether the theorems formalise the prose"),
    ("wave12_tests_readonly", probe_wave12_tests_readonly,
     "Run the Wave 12 Pillar 4 pytest suite and confirm it writes nothing",
     "Assess what the tests check"),
]


def _evidence_line(name: str, r: Dict[str, Any]) -> str:
    try:
        if name == "gq_inverse_gram_circularity":
            return f"rel|G_q - (BB^dag)^+| max {r['max_rel_err_Gq_equals_inverse_gram']:.1e}; random-basis orthonormality {r['max_orthonormality_err_random']:.1e}"
        if name == "isometry_forced_by_polar_step":
            return f"glued 2d iso err after G_q only up to {r['max_glued2d_iso_err_after_Gq_only']:.3f}; random tensors through pipeline iso {r['max_random_pipeline_iso_err']:.1e}, CPTP {r['max_random_pipeline_petz_cptp_err']:.1e}"
        if name == "petz_cptp_tautology_and_independent_fidelity":
            return f"CPTP err on garbage inputs {r['max_cptp_err_on_garbage_inputs']:.1e}; independent F diff {r['max_abs_diff_F_independent']:.1e}"
        if name == "euclidean_vs_gq_whitening":
            r0 = r["rows"][0]
            return f"k={r0['k']}: spin-1/2 eps G {r0['spin_half_4v']['eps_Gq']:.4f} / Euclid {r0['spin_half_4v']['eps_euclid_polar']:.4f} / raw {r0['spin_half_4v']['eps_raw_unnormalised']:.4f}"
        if name == "multiplicity_metric_convention":
            return f"k=4 eps range x{r['k4_eps_range_ratio']:.1f}, k=32 x{r['k32_eps_range_ratio']:.0f}; invariance err max {r['max_star_invariance_err_all_choices']:.1e}"
        if name == "whitened_code_uq_invariance":
            r0 = r["rows"][0]
            return f"k={r0['k']}: raw 4v inv err {r0['raw_4v_singlet_invariance_err']:.1e} vs whitened {r0['whitened_4v_singlet_invariance_err']:.3f}; G_q^1/2 operator-Schmidt rank {r0['Gq_half_operator_schmidt_rank_leg0_vs_rest']}"
        if name == "kinf_singlet_code_distance":
            return f"4v k=inf 1-edge F {r['4valent_2d']['1edge_min_F_Petz']:.6f}, 2-edge F {r['4valent_2d']['2edge_min_F_Petz']:.4f}"
        if name == "spin1_5valent_2edge_optimum":
            return f"wave12 setting F2 {r['wave12_setting_min_F_2edge']:.4f}; rerun best-loss F2 {r['rerun_min_F_2edge_of_best_loss']:.4f}; Haar chi3 F2 {r['haar_chi3_5leg_d2_2edge_min_F_mean']:.4f}"
        if name == "spin1_vs_spinhalf_k_scan":
            return f"spin-1 opt beats spin-1/2 for all k >= {r['smallest_k_from_which_spin1_opt_always_beats_spinhalf']}; fusion mismatches {len(r['fusion_dim_mismatches'])}"
        if name == "spin1_rt_reduction_seed_robustness":
            return (f"12-trial reduction over {r['n_seeds']} seeds {r['reduction_min']:.2f}..{r['reduction_max']:.2f}; large-sample mean-based {r['large_sample_reduction']:.3f}, "
                    f"median-based {r.get('median_based_reduction', float('nan')):.3f}; spin-1/2 max per-state RT err {r.get('spinhalf_max_state_RT_err', float('nan')):.2f}")
        if name == "curvature_topology_controls":
            b = r["by_k"]["inf"]
            return f"k=inf RT err C3 {b['ring_C3']['mean_RT_rel_err']:.4f} C4 {b['ring_C4']['mean_RT_rel_err']:.4f} C5 {b['ring_C5']['mean_RT_rel_err']:.4f} cube {b['wave12_S2_cube8_8leg']['mean_RT_rel_err']:.4f}"
        if name == "jlms_goldilocks_by_construction":
            p = r["per_k"]["inf"]
            return f"k=inf max|F-(1+eta^2)/2| {p['max_abs_F_minus_(1+eta^2)/2']:.1e}; bulk-only count {p['count_from_bulk_clock_quantities_only']}/{p['n_points']}; threshold-grid counts {p['count_range_over_threshold_grid']}"
        if name == "convergence_exponents":
            return f"D_out exponent in (k+2): {r['outside_wedge_D_out_fit_exponent_in_(k+2)']:.2f}"
        if name == "lean_vacuity":
            return f"original exit {r.get('original_exit_code')}; vacuity exit {r.get('vacuity_exit_code')}"
        if name == "wave12_tests_readonly":
            return f"exit {r.get('exit_code')}; tail {r.get('summary_tail')}; git unchanged {r.get('git_status_unchanged')}"
    except Exception as exc:  # noqa: BLE001
        return f"evidence formatting failed: {exc}"
    return ""


def main() -> int:
    global QUICK
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--only", default="", help="comma-separated probe names")
    args = ap.parse_args()
    QUICK = bool(args.quick)
    only = {s.strip() for s in args.only.split(",") if s.strip()}
    t_all = time.time()
    git_before = git_status_lines()
    results: Dict[str, Any] = {
        "mode": "quick" if QUICK else "full",
        "started_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "wave12_dir": str(W12.relative_to(REPO)),
        "probes": {},
        "runtimes_s": {},
    }
    tsv_rows = []
    for name, fn, decision, why in PROBES:
        if only and name not in only:
            continue
        t0 = time.time()
        try:
            r = fn()
            status = "ok"
        except Exception as exc:  # noqa: BLE001
            import traceback

            r = {"error": f"{type(exc).__name__}: {exc}", "traceback": traceback.format_exc()[-1500:]}
            status = "error"
        el = time.time() - t0
        results["probes"][name] = r
        results["runtimes_s"][name] = el
        print(f"[probe] {name}: {status} in {el:.1f}s :: {_evidence_line(name, r) if status == 'ok' else r['error']}", flush=True)
        tsv_rows.append([
            dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            f"probe_{name}", decision, why, f"probe_results_pillar4.json:probes.{name}", (_evidence_line(name, r) if status == "ok" else r["error"]),
        ])
    git_after = git_status_lines()
    results["total_runtime_s"] = time.time() - t_all
    results["git_status_before"] = git_before
    results["git_status_after"] = git_after
    results["foreign_changes_after"] = foreign_changes(git_after)
    payload = to_jsonable(results)
    raw = json.dumps(payload, indent=1, allow_nan=False)
    if ("o" + "r" + "x") in raw.lower():
        raise RuntimeError("banned token in output payload")
    if only and OUT_JSON.exists():
        prev = json.loads(OUT_JSON.read_text())
        prev.setdefault("probes", {}).update(payload["probes"])
        prev.setdefault("runtimes_s", {}).update(payload["runtimes_s"])
        prev["git_status_after"] = payload["git_status_after"]
        prev["foreign_changes_after"] = payload["foreign_changes_after"]
        raw = json.dumps(prev, indent=1, allow_nan=False)
    OUT_JSON.write_text(raw + "\n", encoding="utf-8")
    keep_rows: List[List[str]] = []
    if only and OUT_TSV.exists():
        with OUT_TSV.open("r", encoding="utf-8") as fh:
            old_rows = list(csv.reader(fh, delimiter="\t"))[1:]
        done = {r[1] for r in tsv_rows}
        keep_rows = [r for r in old_rows if r and r[1] not in done]
    with OUT_TSV.open("w", newline="", encoding="utf-8") as fh:
        wr = csv.writer(fh, delimiter="\t", lineterminator="\n")
        wr.writerow(["ts", "phase", "decision", "why", "evidence", "result"])
        for row in keep_rows:
            wr.writerow(row)
        for row in tsv_rows:
            clean = [" ".join(str(c).replace("\t", " ").split()) for c in row]
            clean = ["'" + c if c[:1] in ("=", "+", "-", "@") else c for c in clean]
            wr.writerow(clean)
    print(f"[done] total {results['total_runtime_s']:.1f}s; foreign git changes: {results['foreign_changes_after']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
