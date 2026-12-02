#!/usr/bin/env python3
"""Wave 13 cross-family adversarial audit probes (lead auditor scope).

Scope of this file:
  * Gate 0 Lean 4 Farkas verifier (wave13_farkas_soundness.lean, export_farkas_certificates.py,
    wave13_farkas_4d_graviton_certificates.lean): compile, linkage, literal consistency, bit-exact
    regeneration, exact-rational end-to-end certificate check on the RAW float64 Pillar 2 system,
    Lean mutation tests, and a rigorous (exact-rational) feasibility witness for the +v_pole control.
  * Gate 0 dataset hub (dataset_loaders.py + datasets_manifest.json): independent SHA-256,
    tamper detection, covariance SPD checks.
  * Wave 12 Pillar 2 SDP conditioning: R=8 -> R=10 nesting, svd_tol / row-whitening sweep,
    island membership (bounding box vs true cross-section), exact Farkas exclusion certificate,
    spectral-grid refinement, true 2D exit coupling of the string trajectory.
  * Repository hygiene: HEAD-relative isolation checks.

Usage:
  python3 audit_probes.py [--quick] [--merge] [--only gate0,datasets,p2sdp,p2sr10,p2sexit,p2smod2b,hygiene,pillars]
Writes audit_probe_results.json next to this file (RFC 8259, allow_nan=False).
No original Wave 12 / Gate 0 file is modified: all mutated Lean files live in a temporary directory.
"""

from __future__ import annotations

import argparse
import hashlib
import inspect
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from fractions import Fraction as Fr
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import clarabel
import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
G0_DIR = REPO / "exploratory" / "wave13_gate0_farkas_and_datasets"
P2_DIR = REPO / "exploratory" / "wave12_pillar2_loop_positivity_and_modular_gravity"
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
CERT_LEAN = G0_DIR / "wave13_farkas_4d_graviton_certificates.lean"
SOUND_LEAN = G0_DIR / "wave13_farkas_soundness.lean"
OUT_JSON = HERE / "audit_probe_results.json"
BANNED = chr(111) + chr(114) + chr(120)
S_A = 10 ** 16
S_Y = 10 ** 14

for _p in (str(G0_DIR), str(P2_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import dataset_loaders as dl  # noqa: E402
import export_farkas_certificates as efc  # noqa: E402
import module2c_2loop_goroff_sagnotti_and_1loop_sdp as m2c  # noqa: E402
import module2d_sm_vs_mssm_1loop_sdp_and_genus1_convergence as m2d  # noqa: E402
import pillar2_common as pc  # noqa: E402

# Loop-shifted Wave 10 string points exactly as recorded in module2d_results.json (evaluated_points).
STRING_POINTS = [
    ("4d_optical_hh/FW-B", 3.57310803952725, 2.195956763140699),
    ("4d_optical_hh/FW-flat", 3.634943207039373, 2.232491752218936),
    ("4d_ot_inclusive/FW-B", 3.329492903764553, 2.0518508985527886),
    ("4d_ot_inclusive/FW-flat", 3.5342079493587395, 2.1667126917712745),
]
A3_STRING = 1.1989970162003293e-06


# ----------------------------------------------------------------------------------------------
# Generic helpers
# ----------------------------------------------------------------------------------------------
def _env() -> Dict[str, str]:
    env = dict(os.environ)
    env.update(
        OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2", TORCH_NUM_THREADS="4",
        ELAN_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1",
    )
    return env


def _jsonable(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): _jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_jsonable(v) for v in obj]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        f = float(obj)
        return f if math.isfinite(f) else str(f)
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, np.ndarray):
        return _jsonable(obj.tolist())
    if isinstance(obj, Fr):
        return float(obj)
    if isinstance(obj, int) and abs(obj) > 2 ** 62:
        return str(obj)
    return obj


def run_lean(path: Path, timeout: int = 900) -> Dict[str, Any]:
    t0 = time.time()
    proc = subprocess.run([str(LEAN_BIN), str(path)], capture_output=True, text=True, env=_env(), timeout=timeout, check=False)
    out = proc.stdout + "\n" + proc.stderr
    return {
        "returncode": proc.returncode,
        "seconds": round(time.time() - t0, 2),
        "n_warning": out.lower().count("warning:"),
        "n_error": out.count("error:"),
        "has_sorry": "sorry" in out.lower(),
        "has_ofReduceBool": "ofreducebool" in out.lower(),
        "axiom_lines": [ln.strip() for ln in out.splitlines() if "axiom" in ln],
        "first_error": next((ln.strip() for ln in out.splitlines() if "error" in ln), ""),
    }


def isqrt_up(fr: Fr, k: int = 2 ** 200) -> Fr:
    """Rigorous rational upper bound on sqrt(fr) for fr >= 0."""
    p, q = fr.numerator, fr.denominator
    return Fr(math.isqrt(p * q * k * k) + 1, q * k)


def exact_farkas_check(
    A_raw: np.ndarray,
    b_raw: np.ndarray,
    z_raw: np.ndarray,
    scalar_cols: List[Tuple[int, Optional[float]]],
    psd_blocks: List[Tuple[int, int, int, Optional[float]]],
    nonneg_cols: List[int],
    parabola: Optional[Tuple[int, int]] = None,
) -> Dict[str, Any]:
    """Exact-rational Farkas test for {x : A_raw x = b_raw, x in C}.

    C = scalar columns x_i >= 0 (optionally x_i <= cap), PSD 2x2 blocks [[P,R],[R,Q]] >= 0 (optionally <= cap*I),
    extra nonneg columns, optional parabola (a, b) with a >= b^2 (a >= 0).
    The float64 matrices and the float64 candidate z are converted to exact rationals; the test certifies
    infeasibility iff inf_{x in C} z^T A x  >  z^T b (computed with a rigorous lower bound on the infimum).
    """
    m, n = A_raw.shape
    z = [Fr(float(t)) for t in z_raw]
    used = set(i for i, _ in scalar_cols) | set(nonneg_cols)
    for p, q, r, _ in psd_blocks:
        used |= {p, q, r}
    if parabola:
        used |= set(parabola)
    Aq = {c: [Fr(float(A_raw[r_, c])) for r_ in range(m)] for c in sorted(used)}
    g = {c: sum(Aq[c][r_] * z[r_] for r_ in range(m)) for c in Aq}
    zb = sum(Fr(float(b_raw[r_])) * z[r_] for r_ in range(m))
    inf_lb = Fr(0)
    fails: List[Any] = []
    min_uncapped_sc = None
    min_uncapped_psd_rel = None
    for i, cap in scalar_cols:
        if cap is not None and math.isfinite(cap):
            inf_lb += min(Fr(0), g[i] * Fr(float(cap)))
        else:
            if g[i] < 0:
                fails.append(("scalar", i, float(g[i])))
            min_uncapped_sc = g[i] if min_uncapped_sc is None else min(min_uncapped_sc, g[i])
    for p, q, r, cap in psd_blocks:
        a, d, c = g[p], g[q], g[r] / 2
        tr, det = a + d, a * d - c * c
        if cap is not None and math.isfinite(cap):
            if det >= 0 and tr >= 0:
                s_neg = Fr(0)
            elif det >= 0:
                s_neg = tr
            else:
                s_neg = (tr - isqrt_up((a - d) ** 2 + 4 * c * c)) / 2
            inf_lb += Fr(float(cap)) * s_neg
        else:
            if not (a >= 0 and d >= 0 and det >= 0):
                fails.append(("psd", p, float(a), float(d), float(det)))
            rel = float(det) / max(float(a * d), 1e-300) if a > 0 and d > 0 else -1.0
            min_uncapped_psd_rel = rel if min_uncapped_psd_rel is None else min(min_uncapped_psd_rel, rel)
    for c in nonneg_cols:
        if g[c] < 0:
            fails.append(("nonneg", c, float(g[c])))
    par_term = None
    if parabola:
        ia, ib = parabola
        if g[ia] <= 0:
            fails.append(("parabola", float(g[ia])))
        else:
            par_term = g[ib] * g[ib] / (4 * g[ia])
            inf_lb -= par_term
    margin = inf_lb - zb
    return {
        "z_dot_b": float(zb),
        "inf_lower_bound": float(inf_lb),
        "margin": float(margin),
        "rel_margin": float(margin / abs(zb)) if zb != 0 else 0.0,
        "n_fail": len(fails),
        "fails_head": [list(map(lambda v: v if not isinstance(v, float) else float(v), f)) for f in fails[:5]],
        "certified_infeasible": bool(len(fails) == 0 and margin > 0),
        "min_uncapped_scalar_dual": None if min_uncapped_sc is None else float(min_uncapped_sc),
        "min_uncapped_psd_det_over_diag": min_uncapped_psd_rel,
        "parabola_term": None if par_term is None else float(par_term),
    }


# ----------------------------------------------------------------------------------------------
# Gate 0: Lean Farkas verifier
# ----------------------------------------------------------------------------------------------
def _parse_cert_lean(txt: str) -> Dict[str, Any]:
    vecs = {
        m.group(1): [int(v) for v in re.findall(r"x\d+ := (-?\d+)", m.group(2))]
        for m in re.finditer(r"^def (col_\d+|y_\w+|b_\w+) : Vec38 := \{ (.*) \}$", txt, re.M)
    }
    cases: Dict[str, Any] = {}
    for name in ("neg_im_m", "neg_overshoot"):
        sc = []
        for m in re.finditer(rf"^def scChunk_{name}_\d+ : List .*$", txt, re.M):
            sc += [(int(a), int(b_), int(c), int(d)) for a, b_, c, d in re.findall(r"\((-?\d+), (-?\d+), (-?\d+), col_(\d+)\)", m.group(0))]
        psd = []
        pat = (r"\{ colP := col_(\d+), colQ := col_(\d+), colR := col_(\d+), sjZ := (-?\d+), uUp := (-?\d+), vUp := (-?\d+), "
               r"wUp := (-?\d+), du := (-?\d+), dv := (-?\d+), dw := (-?\d+), hasUp := (true|false) \}")
        for m in re.finditer(rf"^def psdChunk_{name}_\d+ : List PsdCheck .*$", txt, re.M):
            psd += [tuple(int(v) for v in t[:10]) + (t[10] == "true",) for t in re.findall(pat, m.group(0))]
        yl1_sc = sorted(set(int(v) for v in re.findall(rf"scalarBallOk y_{name} cs zhi d (\d+) c", txt)))
        yl1_psd = sorted(set(int(v) for v in re.findall(rf"psdBallOk y_{name} (\d+)", txt)))
        blk = re.search(rf"def {name}_eftAndRhsCheck : Bool :=(.*?)theorem {name}_eft_and_rhs_ok", txt, re.S).group(1)
        eft = {
            "ze2": re.search(r"let ze2 := 2 \* \(ge2 - (-?\d+) \* \((-?\d+) \+ (-?\d+)\)\)", blk).groups(),
            "ueT": re.search(r"let ueT := (-?\d+) \* (-?\d+)", blk).groups(),
            "veT": re.search(r"let veT := (-?\d+) \* (-?\d+)", blk).groups(),
            "wRob": re.search(r"let wRob := absBnd ge3 \+ (-?\d+)", blk).group(1),
            "bTotal": re.search(r"let bTotal := (-?\d+) \* \(2 \* dot38 b_\w+ y_\w+ \+ (-?\d+)\) \+ 2 \* (\d+) \* \(ueT - veT\)", blk).groups(),
            "ze0_margin": re.search(r"decide \((\d+) < ze0\)", blk).group(1),
            "ze2_margin": re.search(r"decide \((\d+) < ze2\)", blk).group(1),
            "b_margin": re.search(r"decide \(bTotal < -(\d+)\)", blk).group(1),
        }
        cases[name] = {"sc": sc, "psd": psd, "yl1_sc": yl1_sc, "yl1_psd": yl1_psd, "eft": eft}
    return {"vecs": vecs, "cases": cases}


def probe_g0_lean_compile(quick: bool) -> Dict[str, Any]:
    res = {"soundness": run_lean(SOUND_LEAN)}
    if not quick:
        res["certificates"] = run_lean(CERT_LEAN)
    return res


def probe_g0_lean_linkage() -> Dict[str, Any]:
    """Static scan: does the certificate file connect to the soundness theorems or state infeasibility?"""
    cert = CERT_LEAN.read_text(encoding="utf-8")
    snd = SOUND_LEAN.read_text(encoding="utf-8")
    thm_stmts = re.findall(r"^theorem (\w+)\s*:(.*?):=", cert, re.S | re.M)
    stmt_mentions_false = [n for n, s in thm_stmts if "False" in s or "¬" in s]
    stmt_mentions_soundness = [n for n, s in thm_stmts if "Wave13Farkas." in s or "conic_farkas" in s]
    master = re.search(r"theorem conic_farkas_infeasibility_sound(.*?):=", snd, re.S).group(1)
    return {
        "cert_imports": re.findall(r"^import .*$", cert, re.M),
        "cert_opens": re.findall(r"^open .*$", cert, re.M),
        "cert_mentions_Wave13Farkas_namespace": "Wave13Farkas." in cert or "open Wave13Farkas" in cert,
        "n_cert_theorems": len(thm_stmts),
        "cert_theorems_stating_False_or_negation": stmt_mentions_false,
        "cert_theorems_citing_soundness": stmt_mentions_soundness,
        "full_theorem_is_conjunction_of_bool_eq_true": all("= true" in s for n, s in thm_stmts if n.endswith("_full_certificate_verified")),
        "soundness_master_theorem_mentions_matrix_A_or_rhs_b": bool(re.search(r"\bA\b|A_mat|Matrix|\bb\s*:", master)),
        "soundness_master_takes_pairing_identity_as_hypothesis": "hcons" in master,
        "soundness_domain": "Int" if "List Int" in snd and "Real" not in snd and "Rat" not in snd else "other",
        "soundness_ball_lemmas_used_in_cert_file": any(k in cert for k in ("scalar_ball_robust", "soc3_ball_robust", "psd2_pairing_nonneg")),
    }


def _regen_gate0() -> Dict[str, Any]:
    sys_d = m2c._build_ir_smeared_system(R=8, p_max=0.995, p_ir=0.01)
    base = efc.build_std_system_matrices(sys_d)
    rank, n_x = base["rank"], base["n_x"]
    A_Z = [[int(round(float(base["A_pre"][r, c]) * S_A)) for c in range(n_x)] for r in range(rank)]
    col_sc_Z = [int(round(float(base["col_sc"][c]) * S_A)) for c in range(n_x)]
    as_Z = int(round(base["a_s"] * S_A))
    bs_Z = int(round(base["b_s"] * S_A))
    ir_neg = m2c._compute_1loop_ir_cut_vector(sys_d, 0.25, 0.05, include_sm=True)
    rhs = {"neg_im_m": (-sys_d["v_pole"], None), "neg_overshoot": (sys_d["v_pole"] + 60.0 * ir_neg["v_ir"], 0.25)}
    certs = {
        k: efc.quantize_and_certify_case(k, sys_d, base, v, lam, S_A, S_Y, A_Z, col_sc_Z, as_Z, bs_Z)
        for k, (v, lam) in rhs.items()
    }
    return {"sys_d": sys_d, "base": base, "A_Z": A_Z, "col_sc_Z": col_sc_Z, "as_Z": as_Z, "bs_Z": bs_Z, "rhs": rhs, "certs": certs}


def probe_g0_literal_consistency(rg: Dict[str, Any]) -> Dict[str, Any]:
    """Compare every trusted Lean literal with an independent regeneration on this machine."""
    parsed = _parse_cert_lean(CERT_LEAN.read_text(encoding="utf-8"))
    vecs = parsed["vecs"]
    base = rg["base"]
    n_sc, n_cp, rank = base["n_sc"], base["n_cp"], base["rank"]
    off_p, off_q, off_r = base["off_p"], base["off_q"], base["off_r"]
    a_mism = sum(1 for c in range(base["n_x"]) for r in range(rank) if vecs[f"col_{c}"][r] != rg["A_Z"][r][c])
    out: Dict[str, Any] = {"A_Z_mismatched_entries": a_mism, "A_Z_entries": base["n_x"] * rank, "cases": {}}
    for name, case in parsed["cases"].items():
        cert = rg["certs"][name]
        y = vecs[f"y_{name}"]
        yl1_true = sum(abs(v) for v in y)
        caps = {i: (zhi, cv, col_i) for i, zhi, cv, col_i in cert["sc_caps"]}
        ups = {j: (u, v, w, uj, sj) for j, u, v, w, uj, sj, _ in cert["psd_up_list"]}
        sc_idx = [t[3] for t in case["sc"]]
        sc_bad = 0
        for cs, zhi, d, i in case["sc"]:
            if i in caps:
                exp = (caps[i][2], caps[i][0], 2 * (yl1_true + caps[i][0]))
            else:
                exp = (0, 0, 2 * yl1_true)
            sc_bad += int((cs, zhi, d) != exp)
        psd_bad = 0
        psd_map_ok = True
        for j, t in enumerate(case["psd"]):
            cp_, cq_, cr_, sjZ, u, v, w, du, dv, dw, has = t
            psd_map_ok &= (cp_, cq_, cr_) == (off_p + j, off_q + j, off_r + j)
            dg = yl1_true + ((abs(u) + abs(v) + 2 * abs(w)) if has else 0)
            exp_up = ups.get(j)
            ok = (du, dv, dw) == (2 * dg, 2 * dg, dg) and has == (exp_up is not None)
            if exp_up is not None:
                ok &= (u, v, w, sjZ) == (exp_up[0], exp_up[1], exp_up[2], exp_up[4])
            psd_bad += int(not ok)
        e = case["eft"]
        extra_true = sum(2 * cv * zhi for _, zhi, cv, _ in cert["sc_caps"]) + sum(4 * uj * u for _, u, _, _, uj, _, _ in cert["psd_up_list"])
        bmargin_true = rg["bs_Z"] * (2 * yl1_true + sum(2 * zhi for _, zhi, _, _ in cert["sc_caps"]) + sum(4 * abs(u) for _, u, _, _, _, _, _ in cert["psd_up_list"]))
        ueT, veT = rg["bs_Z"] * cert["ue_Z"], rg["bs_Z"] * cert["ve_Z"]
        wrob = abs(cert["we_tilde"]) + yl1_true
        soc_rel_margin = (ueT * ueT - veT * veT - wrob * wrob) / (ueT * ueT)
        out["cases"][name] = {
            "y_matches_regenerated": y == cert["y_Z"],
            "b_matches_regenerated": vecs[f"b_{name}"] == cert["b_Z"],
            "yL1_literals_in_theorems": [str(v) for v in sorted(set(case["yl1_sc"] + case["yl1_psd"]))],
            "yL1_equals_sum_abs_y": set(case["yl1_sc"] + case["yl1_psd"]) == {yl1_true},
            "scalar_indices_cover_0_to_n_sc_once": sc_idx == list(range(n_sc)),
            "n_scalar_tuple_mismatches": sc_bad,
            "psd_count": len(case["psd"]),
            "psd_column_mapping_ok": bool(psd_map_ok and len(case["psd"]) == n_cp),
            "n_psd_tuple_mismatches": psd_bad,
            "as_Z_matches": int(e["ze2"][0]) == rg["as_Z"],
            "bs_Z_matches": int(e["bTotal"][0]) == rg["bs_Z"] == int(e["ueT"][0]) == int(e["veT"][0]),
            "bs_Z_positive": rg["bs_Z"] > 0,
            "cap_rhs_constant_literal": str(e["bTotal"][1]),
            "cap_rhs_constant_matches_recomputed": int(e["bTotal"][1]) == extra_true,
            "b_margin_matches_recomputed": int(e["b_margin"]) == bmargin_true,
            "wRob_offset_equals_yL1": int(e["wRob"]) == yl1_true,
            "eft_soc_relative_margin": float(soc_rel_margin),
            "eft_soc_margin_exceeds_bs_rounding_1e-14": bool(soc_rel_margin > 1e-14),
            "min_scalar_ball_safety": float(cert["min_scalar_ball_safety"]),
            "min_psd_ball_safety": float(cert["min_psd_ball_safety"]),
        }
    return out


def probe_g0_raw_exact(rg: Dict[str, Any]) -> Dict[str, Any]:
    """End-to-end: map the Lean y literal back through the SVD to a dual for the RAW float64 system; exact check."""
    parsed = _parse_cert_lean(CERT_LEAN.read_text(encoding="utf-8"))
    sys_d, base = rg["sys_d"], rg["base"]
    n_sc, n_cp = base["n_sc"], base["n_cp"]
    off_p, off_q, off_r, off_e = base["off_p"], base["off_q"], base["off_r"], base["off_e"]
    A_raw = np.hstack([sys_d["C_sc"], sys_d["C_0p"], sys_d["C_4p"], sys_d["C_04"], -sys_d["v_g0"][:, None],
                       -sys_d["v_g2"][:, None], -sys_d["v_a3sq"][:, None], -sys_d["v_a3"][:, None]])
    out = {}
    for name, (v_rhs, lam) in rg["rhs"].items():
        y = np.array([v / S_Y for v in parsed["vecs"][f"y_{name}"]])
        z_raw = base["U"] @ (y / base["s"])
        sc = [(i, (sys_d["sc_meta"][i][3] / lam) if lam else None) for i in range(n_sc)]
        psd = [(off_p + j, off_q + j, off_r + j, (sys_d["cp_meta"][j][3] / lam) if lam else None) for j in range(n_cp)]
        out[name] = exact_farkas_check(A_raw, v_rhs, z_raw, sc, psd, [off_e, off_e + 1], (off_e + 2, off_e + 3))
    return out


def probe_g0_rounding_gaps(rg: Dict[str, Any]) -> Dict[str, Any]:
    """Exact float64 -> integer quantization error of every Lean literal family vs the ball radius Gate 0 allocates.

    The exporter's ball argument allocates at most ONE integer unit (1/S_A absolute) of rounding error per entry of
    A_pre, b_pre, col_sc and the cap constants. float64 products x * 10**16 are only integer-exact below 2**53, so
    literals with |x| > 0.9 carry larger errors. This probe measures the actual errors exactly and compares the
    resulting worst-case pairing perturbation with both the allocated radius and the actual slack of each Lean check.
    """
    base = rg["base"]
    rank, n_x = base["rank"], base["n_x"]
    A = base["A_pre"]
    e_A = max(abs(Fr(float(A[r, c])) * S_A - rg["A_Z"][r][c]) for r in range(rank) for c in range(n_x))
    e_cs = max(abs(Fr(float(base["col_sc"][c])) * S_A - rg["col_sc_Z"][c]) for c in range(n_x))
    e_as = abs(Fr(float(base["a_s"])) * S_A - rg["as_Z"])
    e_bs = abs(Fr(float(base["b_s"])) * S_A - rg["bs_Z"])
    out: Dict[str, Any] = {
        "s_max": float(base["s"].max()), "s_min": float(base["s"].min()),
        "max_abs_err_units": {"A_pre": float(e_A), "col_sc": float(e_cs), "a_s": float(e_as), "b_s": float(e_bs)},
        "max_abs_value": {"A_pre": float(np.abs(A).max()), "col_sc": float(base["col_sc"].max()), "a_s": float(base["a_s"]), "b_s": float(base["b_s"])},
        "allocated_err_units_per_entry": 1,
        "cases": {},
    }
    for name, (v, _lam) in rg["rhs"].items():
        c = rg["certs"][name]
        b_pre = (base["U"].T @ v) / base["s"]
        d_b = [Fr(float(b_pre[r])) * S_A - c["b_Z"][r] for r in range(rank)]
        gap_b = rg["bs_Z"] * 2 * sum(abs(e) * abs(y) for e, y in zip(d_b, c["y_Z"]))
        slack_b = -c["full_b_times_bs"] - c["b_ball_margin_times_bs"]
        yl1 = c["y_l1"]
        worst_sc = None
        for (i, zhi, _cv, col_i) in c["sc_caps"]:
            d_cs = abs(Fr(float(base["col_sc"][i])) * S_A - rg["col_sc_Z"][i])
            act = 2 * yl1 * e_A + 2 * d_cs * zhi
            ratio = Fr(2 * (c["g_Z"][i] + col_i * zhi)) / act
            worst_sc = ratio if worst_sc is None or ratio < worst_sc else worst_sc
        act_e2 = 2 * (e_A * yl1 + e_as * abs(c["ue_Z"] + c["ve_Z"]))
        out["cases"][name] = {
            "max_abs_b_pre": float(np.abs(b_pre).max()),
            "max_abs_err_units_b_pre": float(max(abs(e) for e in d_b)),
            "b_gap_actual_over_allocated": float(gap_b / c["b_ball_margin_times_bs"]),
            "b_slack_over_actual_gap": float(slack_b / gap_b),
            "capped_scalar_min_margin_over_actual_gap": None if worst_sc is None else float(worst_sc),
            "eft_ze2_over_actual_gap": float(Fr(c["ze2"]) / act_e2),
            "allocation_covers_actual_errors": bool(gap_b <= c["b_ball_margin_times_bs"] and e_cs <= 1 and e_as <= 1 and e_A <= 1),
            "actual_slack_covers_actual_errors": bool(slack_b > gap_b and (worst_sc is None or worst_sc > 1) and Fr(c["ze2"]) > act_e2),
        }
    return out


def _clarabel_settings(tol: float = 1e-10) -> Any:
    st = clarabel.DefaultSettings()
    st.verbose = False
    st.tol_gap_abs = st.tol_gap_rel = st.tol_feas = tol
    st.max_iter = 8000
    return st


def probe_g0_positive_control(rg: Dict[str, Any]) -> Dict[str, Any]:
    """+v_pole: Clarabel status, dual-cert attempt, and a rigorous exact-rational feasibility witness."""
    sys_d, base = rg["sys_d"], rg["base"]
    sol, *_ = efc.solve_clarabel_raw(sys_d, base, sys_d["v_pole"], None)
    attempt = "no_exception"
    try:
        efc.quantize_and_certify_case("pos", sys_d, base, sys_d["v_pole"], None, S_A, S_Y, rg["A_Z"], rg["col_sc_Z"], rg["as_Z"], rg["bs_Z"])
    except AssertionError as exc:
        attempt = "AssertionError: " + str(exc)[:80]
    # Interior point of the feasibility problem (zero objective) on the raw system, then exact repair.
    n_sc, n_cp, n_x = base["n_sc"], base["n_cp"], base["n_x"]
    off_p, off_q, off_r, off_e = base["off_p"], base["off_q"], base["off_r"], base["off_e"]
    A_raw = np.hstack([sys_d["C_sc"], sys_d["C_0p"], sys_d["C_4p"], sys_d["C_04"], -sys_d["v_g0"][:, None],
                       -sys_d["v_g2"][:, None], -sys_d["v_a3sq"][:, None], -sys_d["v_a3"][:, None]])
    col_sc, A_pre, rank = base["col_sc"], base["A_pre"], base["rank"]
    b_pre = (base["U"].T @ sys_d["v_pole"]) / base["s"]
    rows, cols, vals, bl, cones = [], [], [], [], []
    rp = 0

    def add(ra, ca, va, nr, bv):
        nonlocal rp
        rows.append(ra + rp); cols.append(ca); vals.append(va); bl.append(bv); rp += nr

    rz, cz = np.nonzero(np.abs(A_pre) > 1e-15)
    add(rz, cz, A_pre[rz, cz], rank, b_pre); cones.append(clarabel.ZeroConeT(rank))
    add(np.arange(n_sc), np.arange(n_sc), -np.ones(n_sc), n_sc, np.zeros(n_sc))
    add(np.arange(3), off_e + np.arange(3), -np.ones(3), 3, np.zeros(3))
    cones.append(clarabel.NonnegativeConeT(n_sc + 3))
    for j in range(n_cp):
        add(np.array([0, 0, 1, 1, 2]), np.array([off_p + j, off_q + j, off_p + j, off_q + j, off_r + j]),
            np.array([-1.0, -1.0, -1.0, 1.0, -2.0]), 3, np.zeros(3)); cones.append(clarabel.SecondOrderConeT(3))
    a_s, b_s = base["a_s"], base["b_s"]
    add(np.array([0, 1, 2]), np.array([off_e + 2, off_e + 2, off_e + 3]), np.array([-a_s, -a_s, -b_s]), 3, np.array([1.0, -1.0, 0.0]))
    cones.append(clarabel.SecondOrderConeT(3))
    A_sp = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(rp, n_x))
    fsol = clarabel.DefaultSolver(sp.csc_matrix((n_x, n_x)), np.zeros(n_x), A_sp, np.concatenate(bl), cones, _clarabel_settings(1e-9)).solve()
    x = np.asarray(fsol.x) * col_sc
    # Exact repair. Structural fact (checked below): the PSD off-diagonal columns C_04 and v_a3 touch ONLY the 9 M04
    # rows and v_pole vanishes there, so R_j := 0 and a3 := 0 satisfy those rows exactly and leave every 2x2 block
    # diagonal (PSD <=> P, Q >= 0). The remaining 29 rows form a nonnegative LP; free 29 well-conditioned columns
    # (pivoted QR on slack-weighted columns), fix all other variables at their exact float values, solve exactly.
    from scipy.linalg import qr as _qr

    m04 = list(range(3 * (sys_d["R"] + 1), 4 * (sys_d["R"] + 1)))
    struct_ok = bool(np.all(np.abs(A_raw[np.ix_([r for r in range(A_raw.shape[0]) if r not in m04], list(range(off_r, off_e)) + [off_e + 3])]) == 0)
                     and np.all(sys_d["v_pole"][m04] == 0))
    x[off_r:off_e] = 0.0
    x[off_e + 3] = 0.0
    rows = [r for r in range(A_raw.shape[0]) if r not in m04]
    cand = list(range(n_sc)) + list(range(off_p, off_r)) + [off_e, off_e + 1, off_e + 2]
    slack = np.maximum(x[cand], 0.0)
    _, _, piv = _qr(A_raw[np.ix_(rows, cand)] * slack[None, :], pivoting=True, mode="economic")
    basis = [cand[int(c)] for c in piv[:len(rows)]]
    others = [c for c in range(n_x) if c not in set(basis)]
    m = len(rows)
    rhs = [Fr(float(sys_d["v_pole"][r])) - sum(Fr(float(A_raw[r, c])) * Fr(float(x[c])) for c in others if x[c] != 0.0) for r in rows]
    M = [[Fr(float(A_raw[r, c])) for c in basis] + [rhs[k]] for k, r in enumerate(rows)]
    for col in range(m):  # exact Gauss-Jordan
        piv = max(range(col, m), key=lambda r: abs(M[r][col]))
        if M[piv][col] == 0:
            return {"clarabel_status": str(sol.status), "dual_cert_attempt": attempt, "exact_witness": "singular basis"}
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [v / pv for v in M[col]]
        for r in range(m):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                M[r] = [a - f * b for a, b in zip(M[r], M[col])]
    xb = {c: M[k][m] for k, c in enumerate(basis)}
    xe = {c: (xb[c] if c in xb else Fr(float(x[c]))) for c in range(n_x)}
    min_scalar = min(xe[i] for i in range(n_sc))
    psd_min_det = min(xe[off_p + j] * xe[off_q + j] - xe[off_r + j] ** 2 for j in range(n_cp))
    psd_min_diag = min(min(xe[off_p + j], xe[off_q + j]) for j in range(n_cp))
    g0, g2, a3sq, a3 = (xe[off_e + k] for k in range(4))
    feasible = bool(min_scalar >= 0 and psd_min_det >= 0 and psd_min_diag >= 0 and g0 >= 0 and g2 >= 0 and a3sq >= a3 * a3)
    # exact residual of the repaired point over ALL 38 rows
    res_max = max(abs(sum(Fr(float(A_raw[r, c])) * xe[c] for c in range(n_x) if xe[c] != 0) - Fr(float(sys_d["v_pole"][r]))) for r in range(A_raw.shape[0]))
    feasible = feasible and res_max == 0 and struct_ok
    return {
        "structural_decoupling_of_M04_rows": struct_ok,
        "clarabel_status_max_g0": str(sol.status),
        "clarabel_status_feasibility": str(fsol.status),
        "dual_cert_attempt": attempt,
        "exact_witness_feasible": feasible,
        "exact_residual_max_abs": float(res_max),
        "witness_min_scalar": float(min_scalar),
        "witness_min_psd_det": float(psd_min_det),
        "witness_eft": [float(g0), float(g2), float(a3sq), float(a3)],
    }


def _lean_sections(txt: str) -> Tuple[str, str, str]:
    i1 = txt.index("def y_neg_im_m")
    i2 = txt.index("def y_neg_overshoot")
    return txt[:i1], txt[i1:i2], txt[i2:]


def probe_g0_lean_mutations(tmpdir: Path) -> Dict[str, Any]:
    """Mutation tests on a reduced (neg_im_m only) copy of the certificate file."""
    txt = CERT_LEAN.read_text(encoding="utf-8")
    head, sec, _ = _lean_sections(txt)
    tail = "end Wave13FarkasCerts\n\n#print axioms Wave13FarkasCerts.neg_im_m_full_certificate_verified\n"
    parsed = _parse_cert_lean(txt)
    yl1 = sum(abs(v) for v in parsed["vecs"]["y_neg_im_m"])
    variants: Dict[str, str] = {"baseline_reduced": sec}
    # (1) +v_pole right-hand side: b -> -b (b_pre(+v_pole) = -b_pre(-v_pole) exactly), same y. Must FAIL.
    b_line = re.search(r"^def b_neg_im_m : Vec38 := \{ (.*) \}$", sec, re.M)
    neg_b = "def b_neg_im_m : Vec38 := { " + ", ".join(f"x{i} := {-int(v)}" for i, v in enumerate(re.findall(r"x\d+ := (-?\d+)", b_line.group(1)))) + " }"
    variants["plus_v_pole_rhs_same_y"] = sec.replace(b_line.group(0), neg_b)
    # (2) zero robustness radius: yL1 -> 0, every delta/du/dv/dw -> 0, b-margin -> 0. Lean should still ACCEPT
    #     (demonstrates that the ball radius is a trusted literal, not tied to y inside Lean).
    m2 = sec.replace(f" {2 * yl1}, col_", " 0, col_").replace(f"d {yl1} c", "d 0 c").replace(f"psdBallOk y_neg_im_m {yl1}", "psdBallOk y_neg_im_m 0")
    m2 = m2.replace(f"du := {2 * yl1}, dv := {2 * yl1}, dw := {yl1}", "du := 0, dv := 0, dw := 0")
    m2 = m2.replace(f"absBnd ge3 + {yl1}", "absBnd ge3 + 0").replace(f"decide ({2 * yl1} < ze0)", "decide (0 < ze0)").replace(f"decide ({2 * yl1} < ze1)", "decide (0 < ze1)")
    m2 = re.sub(r"decide \(bTotal < -\d+\)", "decide (bTotal < -0)", m2)
    variants["zero_ball_radius"] = m2
    # (3) understated yL1 (1/1000 of sum|y|) with deltas recomputed from it: Lean ACCEPTS a radius that no longer bounds y.
    small = yl1 // 1000
    m3 = sec.replace(f" {2 * yl1}, col_", f" {2 * small}, col_").replace(f"d {yl1} c", f"d {small} c").replace(f"psdBallOk y_neg_im_m {yl1}", f"psdBallOk y_neg_im_m {small}")
    m3 = m3.replace(f"du := {2 * yl1}, dv := {2 * yl1}, dw := {yl1}", f"du := {2 * small}, dv := {2 * small}, dw := {small}")
    variants["understated_yL1_div_1000"] = m3
    out = {}
    for name, body in variants.items():
        p = tmpdir / f"mut_{name}.lean"
        p.write_text(head + body + tail, encoding="utf-8")
        r = run_lean(p)
        out[name] = {"accepted": r["returncode"] == 0, "seconds": r["seconds"], "first_error": r["first_error"][:160], "axiom_lines": r["axiom_lines"]}
    out["expected"] = {"baseline_reduced": True, "plus_v_pole_rhs_same_y": False, "zero_ball_radius": True, "understated_yL1_div_1000": True}
    return out


# ----------------------------------------------------------------------------------------------
# Gate 0: dataset hub
# ----------------------------------------------------------------------------------------------
def probe_datasets(tmpdir: Path) -> Dict[str, Any]:
    mf = dl.load_manifest()
    root = dl.get_cache_root()
    sha_ok, sizes_ok = 0, 0
    bad = []
    for key, ent in mf["files"].items():
        p = root / ent["rel_path"]
        h = hashlib.sha256(p.read_bytes()).hexdigest()
        sha_ok += int(h == ent["sha256"])
        sizes_ok += int(p.stat().st_size == ent["bytes"])
        if h != ent["sha256"]:
            bad.append(key)
    # Tamper detection on a private copy: flip one byte in DESI DR2 mean; delete one file.
    tcache = tmpdir / "tamper_cache"
    for key in ("desi_dr2_mean", "desi_dr2_cov"):
        dst = tcache / mf["files"][key]["rel_path"]
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(root / mf["files"][key]["rel_path"], dst)
    tp = tcache / mf["files"]["desi_dr2_mean"]["rel_path"]
    raw = bytearray(tp.read_bytes())
    raw[-2] = raw[-2] ^ 0x01
    tp.write_bytes(bytes(raw))
    old = os.environ.get("QG_DATA_CACHE")
    os.environ["QG_DATA_CACHE"] = str(tcache)
    try:
        try:
            dl.load_desi_dr2_bao()
            tamper = "NOT DETECTED"
        except AssertionError as exc:
            tamper = "detected: " + str(exc)[:60]
        try:
            dl.verified_path("planck_tt")
            missing = "NOT DETECTED"
        except FileNotFoundError:
            missing = "detected (FileNotFoundError)"
    finally:
        if old is None:
            os.environ.pop("QG_DATA_CACHE", None)
        else:
            os.environ["QG_DATA_CACHE"] = old
    # Covariance positive-definiteness (the Gate 0 tests only check this for the two BAO matrices).
    d2, s12 = dl.load_desi_dr2_bao(), dl.load_sdss_dr12_fs8()
    des, pan = dl.load_desy5_sn(), dl.load_pantheon_plus_sn()
    ev_des_sys = np.linalg.eigvalsh(des["cov_sys"])
    ev_des_full = np.linalg.eigvalsh(des["cov_sys"] + np.diag(des["MUERR_FINAL"] ** 2))
    ev_pan = np.linalg.eigvalsh(pan["cov"])
    dr1 = np.loadtxt(dl.verified_path("desi_dr1_cov"))
    loader_names = [n for n in dir(dl) if n.startswith("load_")]
    return {
        "n_files": len(mf["files"]),
        "sha256_match": sha_ok,
        "size_match": sizes_ok,
        "sha_mismatch_keys": bad,
        "tamper_one_byte": tamper,
        "missing_file": missing,
        "min_eig": {
            "desi_dr2": float(np.linalg.eigvalsh(d2["cov"]).min()),
            "desi_dr1": float(np.linalg.eigvalsh(dr1).min()),
            "sdss_dr12_fs": float(np.linalg.eigvalsh(s12["cov"]).min()),
            "pantheon_plus_stat_sys": float(ev_pan.min()),
            "des_sn5yr_covsys_only": float(ev_des_sys.min()),
            "des_sn5yr_covsys_plus_diag_muerr2": float(ev_des_full.min()),
        },
        "des_covsys_n_negative_eigs": int(np.sum(ev_des_sys < 0)),
        "des_covsys_rel_min_eig": float(ev_des_sys.min() / ev_des_sys.max()),
        "symmetry_max_abs": {
            "des_covsys": float(np.max(np.abs(des["cov_sys"] - des["cov_sys"].T))),
            "pantheon": float(np.max(np.abs(pan["cov"] - pan["cov"].T))),
        },
        "loaders": loader_names,
        "desi_dr1_has_loader": any("desi_dr1" in n for n in loader_names),
        "manifest_desi_dr2_min_eig": mf["validation_checks"]["bao_and_rsd"]["desi_dr2_cov_min_eig"],
    }


# ----------------------------------------------------------------------------------------------
# Pillar 2: SDP conditioning and island membership
# ----------------------------------------------------------------------------------------------
def build_dense_system(R: int, dens: int, extend: Any = False) -> Dict[str, Any]:
    """module2c._build_ir_smeared_system with a `dens`-times denser heavy-mass grid (source substitution in memory).

    extend=True additionally (i) extends the explicit heavy-mass grid from m2 = 2000 to m2 = 20000, (ii) raises the
    spin truncation from J <= min(40, 2.5 sqrt(m2) + 8) to J <= min(80, 5 sqrt(m2) + 16), and (iii) uses a 4x denser,
    wider impact-parameter grid b in [0.25, 600] (224 columns instead of 56). Every truncation of the original
    grid is therefore relaxed; the original columns are not a subset, but the row functionals are identical.
    """
    src = inspect.getsource(m2c._build_ir_smeared_system)
    ext = {"m2", "J", "b"} if extend is True else set(extend or ())
    hi = f"np.geomspace(60.0, 2000.0, {11 * dens})" + (f", np.geomspace(2000.0, 20000.0, {6 * dens})" if "m2" in ext else "")
    subs = [("np.geomspace(1.0, 4.0, 16)", f"np.geomspace(1.0, 4.0, {16 * dens})"),
            ("np.geomspace(4.0, 60.0, 18)", f"np.geomspace(4.0, 60.0, {18 * dens})"),
            ("np.geomspace(60.0, 2000.0, 11)", hi)]
    if "J" in ext:
        subs.append(("jmax = min(40, int(2.5 * math.sqrt(m2) + 8))", "jmax = min(80, int(5.0 * math.sqrt(m2) + 16))"))
    if "b" in ext:
        subs.append(("np.concatenate([np.linspace(0.5, 40.0, 28), np.geomspace(40.0, 300.0, 28)])",
                     "np.concatenate([np.linspace(0.25, 40.0, 112), np.geomspace(40.0, 600.0, 112)])"))
    if "b_in_range" in ext:  # 4x denser b sampling inside the ORIGINAL range [0.5, 300] only
        subs.append(("np.concatenate([np.linspace(0.5, 40.0, 28), np.geomspace(40.0, 300.0, 28)])",
                     "np.concatenate([np.linspace(0.5, 40.0, 112), np.geomspace(40.0, 300.0, 112)])"))
    for a, b_ in subs:
        assert a in src, f"grid literal not found: {a}"
        src = src.replace(a, b_)
    ns = dict(m2c.__dict__)
    exec(src, ns)  # noqa: S102 - trusted repository source, in-memory only
    return ns["_build_ir_smeared_system"](R=R, p_max=0.995, p_ir=0.01)


def _pinned_raw_system(sys_d, v_rhs, lam_cap, corner, fixed):
    """Raw (unscaled) pinned-EFT system and its cone description for exact_farkas_check."""
    sc_idx = [i for i, (ch, _m2, J, _c) in enumerate(sys_d["sc_meta"]) if not (corner == "no_j0" and ch in ("h0+", "h0-") and J == 0)]
    n_sc, n_cp = len(sc_idx), sys_d["C_0p"].shape[1]
    a3 = fixed["a3"]
    b_raw = v_rhs + a3 * sys_d["v_a3"] + a3 * a3 * sys_d["v_a3sq"] + fixed["g0"] * sys_d["v_g0"] + fixed["g2"] * sys_d["v_g2"]
    A_raw = np.hstack([sys_d["C_sc"][:, sc_idx], sys_d["C_0p"], sys_d["C_4p"], sys_d["C_04"], -sys_d["v_a3sq"][:, None]])
    off_p, off_q, off_r, off_e = n_sc, n_sc + n_cp, n_sc + 2 * n_cp, n_sc + 3 * n_cp

    def cap(c):
        return (c / lam_cap) if (lam_cap and math.isfinite(c)) else None

    sc_cols = [(k, cap(sys_d["sc_meta"][i][3])) for k, i in enumerate(sc_idx)]
    psd = [(off_p + j, off_q + j, off_r + j, cap(sys_d["cp_meta"][j][3])) for j in range(n_cp)]
    return A_raw, b_raw, sc_cols, psd, [off_e]


def eft_problem(sys_d, v_rhs, lam_cap, corner, fixed, objective=None, svd_tol=1e-12, return_cert=False, variant=0):
    """Pillar 2 cone structure (module2d._solve_rescaled_sdp) with chosen EFT coefficients pinned.

    fixed: dict with 'a3' (required) and optionally 'g0', 'g2'; unpinned g0/g2 become >= 0 variables.
    a3sq = a3^2 + t with t >= 0. objective: (name, +1 max | -1 min) or None (pure feasibility).
    """
    sc_idx = np.array([i for i, (ch, _m2, J, _c) in enumerate(sys_d["sc_meta"]) if not (corner == "no_j0" and ch in ("h0+", "h0-") and J == 0)], dtype=int)
    C_sc = sys_d["C_sc"][:, sc_idx]
    n_sc, n_cp = C_sc.shape[1], sys_d["C_0p"].shape[1]
    a3 = fixed["a3"]
    b_raw = v_rhs + a3 * sys_d["v_a3"] + a3 * a3 * sys_d["v_a3sq"]
    extra, names = [-sys_d["v_a3sq"][:, None]], ["t"]
    for nm in ("g0", "g2"):
        if nm in fixed:
            b_raw = b_raw + fixed[nm] * sys_d[f"v_{nm}"]
        else:
            extra.append(-sys_d[f"v_{nm}"][:, None]); names.append(nm)
    A_raw = np.hstack([C_sc, sys_d["C_0p"], sys_d["C_4p"], sys_d["C_04"]] + extra)
    n_e = len(names)
    n_x = n_sc + 3 * n_cp + n_e
    off_p, off_q, off_r, off_e = n_sc, n_sc + n_cp, n_sc + 2 * n_cp, n_sc + 3 * n_cp
    cn = np.linalg.norm(A_raw, axis=0)
    col_sc = 1.0 / np.maximum(cn, 1e-12)
    for j in range(n_cp):
        col_sc[[off_p + j, off_q + j, off_r + j]] = 1.0 / max(cn[off_p + j], cn[off_q + j], cn[off_r + j], 1e-12)
    U, s, Vt = np.linalg.svd(A_raw * col_sc[None, :], full_matrices=False)
    rank = int(np.sum(s > svd_tol * s[0]))
    p_exp = 1.0 if variant == 2 else 0.0  # variant 2: whitened rows (A_pre = Vt, b_pre = U^T b / s)
    A_pre = (s[:rank, None] ** (1.0 - p_exp)) * Vt[:rank]
    b_pre = (U[:, :rank].T @ b_raw) / (s[:rank] ** p_exp)
    rows, cols, vals, bl, cones = [], [], [], [], []
    rp = 0

    def add(ra, ca, va, nr, bv):
        nonlocal rp
        rows.append(ra + rp); cols.append(ca); vals.append(va); bl.append(bv); rp += nr

    rz, cz = np.nonzero(np.abs(A_pre) > 1e-15)
    add(rz, cz, A_pre[rz, cz], rank, b_pre); cones.append(clarabel.ZeroConeT(rank))
    n_nn = n_sc
    add(np.arange(n_sc), np.arange(n_sc), -np.ones(n_sc), n_sc, np.zeros(n_sc))
    sc_caps: List[Optional[float]] = [None] * n_sc
    if lam_cap:
        ci, cv = [], []
        for k_i, oi in enumerate(sc_idx):
            cg = sys_d["sc_meta"][int(oi)][3]
            if math.isfinite(cg):
                ci.append(k_i); cv.append(cg / lam_cap); sc_caps[k_i] = cg / lam_cap
        ci_a, cv_a = np.array(ci, dtype=int), np.array(cv)
        rs = 1.0 / np.maximum(col_sc[ci_a], np.maximum(cv_a, 1e-6))
        add(np.arange(len(ci_a)), ci_a, col_sc[ci_a] * rs, len(ci_a), cv_a * rs); n_nn += len(ci_a)
    add(np.arange(n_e), off_e + np.arange(n_e), -np.ones(n_e), n_e, np.zeros(n_e)); n_nn += n_e
    cones.append(clarabel.NonnegativeConeT(n_nn))
    psd_caps: List[Optional[float]] = [None] * n_cp
    for j in range(n_cp):
        pj, qj, rj = off_p + j, off_q + j, off_r + j
        add(np.array([0, 0, 1, 1, 2]), np.array([pj, qj, pj, qj, rj]), np.array([-1.0, -1.0, -1.0, 1.0, -2.0]), 3, np.zeros(3))
        cones.append(clarabel.SecondOrderConeT(3))
        cg = sys_d["cp_meta"][j][3]
        if lam_cap and math.isfinite(cg):
            u_j = cg / lam_cap; psd_caps[j] = u_j
            sj = float(col_sc[pj]); rs_j = 1.0 / max(sj, u_j, 1e-6)
            add(np.array([0, 0, 1, 1, 2]), np.array([pj, qj, pj, qj, rj]), np.array([sj, sj, sj, -sj, 2.0 * sj]) * rs_j, 3, np.array([2.0 * u_j, 0.0, 0.0]) * rs_j)
            cones.append(clarabel.SecondOrderConeT(3))
    A_sp = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(rp, n_x))
    c = np.zeros(n_x)
    if objective:
        k = off_e + names.index(objective[0])
        c[k] = -float(objective[1]) * col_sc[k]
    st = _clarabel_settings(1e-10 if variant == 0 else 1e-8)
    if variant == 0:
        st.equilibrate_max_scaling = 1e6
        st.equilibrate_min_scaling = 1e-6
    sol = clarabel.DefaultSolver(sp.csc_matrix((n_x, n_x)), c, A_sp, np.concatenate(bl), cones, st).solve()
    out: Dict[str, Any] = {"status": str(sol.status), "rank": rank, "variant": variant}
    if objective and str(sol.status) in ("Solved", "AlmostSolved"):
        k = off_e + names.index(objective[0])
        out["value"] = float(np.asarray(sol.x)[k] * col_sc[k])
    if return_cert and str(sol.status) == "PrimalInfeasible":
        y = np.asarray(sol.z)[:rank]
        z_raw = U[:, :rank] @ (y / (s[:rank] ** p_exp))
        sc_cols = [(i, sc_caps[i]) for i in range(n_sc)]
        psd = [(off_p + j, off_q + j, off_r + j, psd_caps[j]) for j in range(n_cp)]
        nn = [off_e + k for k in range(n_e)]
        out["exact"] = exact_farkas_check(A_raw, b_raw, z_raw, sc_cols, psd, nn, None)
        out["_z_raw"] = z_raw
    return out


def probe_p2s_nesting() -> Dict[str, Any]:
    """R=8 constraints are exact linear combinations of R=10 constraints => every R=10 upper bound <= R=8 bound."""
    s8 = m2c._build_ir_smeared_system(R=8)
    s10 = m2c._build_ir_smeared_system(R=10)
    A8 = np.hstack([s8["C_sc"], s8["C_0p"], s8["C_4p"], s8["C_04"], s8["v_pole"][:, None]])
    A10 = np.hstack([s10["C_sc"], s10["C_0p"], s10["C_4p"], s10["C_04"], s10["v_pole"][:, None]])
    T, *_ = np.linalg.lstsq(A10.T, A8.T, rcond=None)
    rel = float(np.linalg.norm(A10.T @ T - A8.T) / np.linalg.norm(A8.T))
    d = json.loads((P2_DIR / "module2d_results.json").read_text(encoding="utf-8"))
    bb8 = {(r["theory"], r["mu_label"]): r for r in d["sm_vs_mssm_vs_pure_gr_sdp"]["bridgeB_R8_bakeoff"]}
    bb10 = {(r["theory"], r["mu_label"]): r for r in d["sm_vs_mssm_vs_pure_gr_sdp"]["bridgeB_R10_refinement"]}
    keys = ("g0_max", "g2_max", "a3sq_max", "a3_max_soc")
    viol = []
    n_cmp = 0
    for k in bb8:
        for q in keys:
            n_cmp += 1
            if bb10[k][q] > bb8[k][q]:
                viol.append({"case": f"{k[0]}/{k[1]}", "quantity": q, "R8": bb8[k][q], "R10_39rows": bb10[k][q], "excess_pct": 100 * (bb10[k][q] / bb8[k][q] - 1)})
    L = d["loop_shifted_string_compatibility"]
    w10 = []
    for corner in ("std", "noj0"):
        for q in keys:
            a, b_ = L[f"bounds_R8_{corner}"][q], L[f"bounds_R10_{corner}"][q]
            n_cmp += 1
            if b_ > a:
                w10.append({"case": f"Wave10/{corner}", "quantity": q, "R8": a, "R10_39rows": b_, "excess_pct": 100 * (b_ / a - 1)})
    tree8, tree10 = d["parameters"]["noj0_tree_g2_R8"], d["parameters"]["noj0_tree_g2_R10"]
    return {
        "row_space_nesting_rel_residual": rel,
        "n_upper_bound_comparisons": n_cmp,
        "bridgeB_violations": viol,
        "wave10_violations": w10,
        "n_violations": len(viol) + len(w10) + int(tree10 > tree8),
        "noj0_tree_g2": {"R8": tree8, "R10_39rows": tree10},
    }


def probe_p2s_svd_sweep(quick: bool) -> Dict[str, Any]:
    s8 = m2c._build_ir_smeared_system(R=8)
    s10 = m2c._build_ir_smeared_system(R=10)
    m_bb = 1.80e18
    lam = (m_bb / pc.M_PL_GEV) ** 2
    v8, fl8, _, _ = m2d._build_ir_rhs_and_floors(s8, "SM_plus_GR", m_bb, pc.M_Z_GEV, lam)
    v10, fl10, _, _ = m2d._build_ir_rhs_and_floors(s10, "SM_plus_GR", m_bb, pc.M_Z_GEV, lam)

    def one(sd, v, fl, tol, pexp, obj=0, corner="std", lam_=lam):
        try:
            r = m2d._solve_rescaled_sdp(sd, v, obj, True, lam_, corner, fl, tol, True, pexp)
            return {"status": r["status"], "value": r["obj_phys"], "rows": r["svd_rows_kept"], "rel_eq_res_full": r["rel_eq_res"]}
        except AssertionError as exc:
            return {"status": "FAIL", "error": str(exc)[:80]}

    table = {"R8_38rows": one(s8, v8, fl8, 1e-12, None)}
    tols = (3e-5, 1e-8, 1e-12) if quick else (3e-5, 1e-6, 1e-8, 1e-10, 1e-12)
    for tol in tols:
        for pexp in (0.0, 1.0):
            table[f"R10_tol{tol:.0e}_p{int(pexp)}"] = one(s10, v10, fl10, tol, pexp)
    # Wave 10 benchmark no_j0 bounds used by the string-point check (svd 3e-5 vs all rows)
    lam_w = pc.gn_mgap2_4d(pc.G_S_BENCHMARK, pc.V6_BENCHMARK)
    vw10, flw10, _, _ = m2d._build_ir_rhs_and_floors(s10, "SM_plus_GR", pc.M_GAP_BENCHMARK_GEV, pc.M_Z_GEV, lam_w)
    vw8, flw8, _, _ = m2d._build_ir_rhs_and_floors(s8, "SM_plus_GR", pc.M_GAP_BENCHMARK_GEV, pc.M_Z_GEV, lam_w)
    w10 = {}
    for lbl, sd, v, fl, tol, pexp in (("R8_38rows", s8, vw8, flw8, 1e-12, None), ("R10_39rows", s10, vw10, flw10, 3e-5, None),
                                      ("R10_46rows_p0", s10, vw10, flw10, 1e-12, 0.0), ("R10_46rows_p1", s10, vw10, flw10, 1e-12, 1.0)):
        w10[lbl] = {"g0_max": one(sd, v, fl, tol, pexp, 0, "no_j0", lam_w), "g2_max": one(sd, v, fl, tol, pexp, 1, "no_j0", lam_w)}
    g = [table[k]["value"] for k in table if k.startswith("R10_tol1e-12") and "value" in table[k]]
    return {
        "bridgeB_SM_MZ_g0_max": table,
        "wave10_noj0": w10,
        "R10_full_rank_formulation_spread_pct": (100 * (max(g) - min(g)) / min(g)) if len(g) == 2 else None,
        "R10_39rows_vs_46rows_p0_pct": 100 * (table["R10_tol3e-05_p0"]["value"] / table["R10_tol1e-12_p0"]["value"] - 1)
        if "value" in table.get("R10_tol1e-12_p0", {}) else None,
    }


def probe_p2s_island_membership(quick: bool) -> Dict[str, Any]:
    lam = pc.gn_mgap2_4d(pc.G_S_BENCHMARK, pc.V6_BENCHMARK)
    systems = [("R8", m2c._build_ir_smeared_system(R=8))]
    if not quick:
        systems.append(("R8_dense2x", build_dense_system(8, 2)))
    out: Dict[str, Any] = {"lambda": lam, "systems": {}}
    for lbl, sd in systems:
        v, fl, _, _ = m2d._build_ir_rhs_and_floors(sd, "SM_plus_GR", pc.M_GAP_BENCHMARK_GEV, pc.M_Z_GEV, lam)
        res: Dict[str, Any] = {"n_scalar_states": int(sd["C_sc"].shape[1]), "n_psd_blocks": int(sd["C_0p"].shape[1])}
        for corner in ("std", "no_j0"):
            cres: Dict[str, Any] = {}
            cres["tree_VS_point_feasibility"] = eft_problem(sd, v, lam, corner, {"g0": pc.VS_TREE_G0, "g2": pc.VS_TREE_G2, "a3": 0.0})["status"]
            pts = []
            for nm, g0, g2 in STRING_POINTS:
                hi = eft_problem(sd, v, lam, corner, {"g0": g0, "a3": A3_STRING}, ("g2", +1))
                lo = eft_problem(sd, v, lam, corner, {"g0": g0, "a3": A3_STRING}, ("g2", -1))
                feas = eft_problem(sd, v, lam, corner, {"g0": g0, "g2": g2, "a3": A3_STRING})
                pts.append({"point": nm, "g0": g0, "g2": g2, "g2_min_at_g0": lo.get("value"), "g2_max_at_g0": hi.get("value"),
                            "slice_status": [lo["status"], hi["status"]], "pinned_point_status": feas["status"],
                            "g2_excess_over_max_pct": 100 * (g2 / hi["value"] - 1) if hi.get("value") else None})
            cres["string_points"] = pts
            # box-test false positives: inside [g0_min,g0_max] x [g2_min,g2_max] (module2d R8 no_j0 box) yet infeasible
            if corner == "no_j0":
                cres["box_corners"] = {f"{g0},{g2}": eft_problem(sd, v, lam, corner, {"g0": g0, "g2": g2, "a3": 0.0})["status"]
                                       for g0, g2 in ((0.05, 3.70), (10.5, 0.01), (0.05, 0.01), (10.5, 3.70), (5.0, 1.8))}
            res[corner] = cres
        out["systems"][lbl] = res
    return out


def probe_p2s_exclusion_certificate() -> Dict[str, Any]:
    """Exact-rational Farkas certificate that each pinned string point lies OUTSIDE the R=8 islands (raw float64 system)."""
    lam = pc.gn_mgap2_4d(pc.G_S_BENCHMARK, pc.V6_BENCHMARK)
    sd = m2c._build_ir_smeared_system(R=8)
    v, _, _, _ = m2d._build_ir_rhs_and_floors(sd, "SM_plus_GR", pc.M_GAP_BENCHMARK_GEV, pc.M_Z_GEV, lam)
    out = {}
    for corner in ("no_j0", "std"):
        for nm, g0, g2 in STRING_POINTS:
            tried = []
            for variant in (0, 1, 2):  # default settings, Clarabel default equilibration, whitened rows
                r = eft_problem(sd, v, lam, corner, {"g0": g0, "g2": g2, "a3": A3_STRING}, None, 1e-12, return_cert=True, variant=variant)
                tried.append(r["status"])
                if "exact" in r and r["exact"]["certified_infeasible"]:
                    break
            out[f"{corner}:{nm}"] = {"statuses_tried": tried, **({k: r["exact"][k] for k in ("certified_infeasible", "rel_margin", "n_fail", "z_dot_b", "inf_lower_bound")} if "exact" in r else {"certified_infeasible": False})}
    return out


def probe_p2s_r10_truncated_exclusion() -> Dict[str, Any]:
    """The same pinned-point test on R = 10 with module2d's own truncation (svd_tol = 3e-5, 39 of 46 rows).

    Truncation turns the R = 10 problem into a relaxation of the full R = 10 problem, so it is the most favourable
    reading of module2d's 'inside R = 10 (no_j0)' claim. The exact check is run against the full 46-row raw system.
    """
    lam = pc.gn_mgap2_4d(pc.G_S_BENCHMARK, pc.V6_BENCHMARK)
    s10 = m2c._build_ir_smeared_system(R=10)
    v10, _, _, _ = m2d._build_ir_rhs_and_floors(s10, "SM_plus_GR", pc.M_GAP_BENCHMARK_GEV, pc.M_Z_GEV, lam)
    out: Dict[str, Any] = {}
    for corner in ("no_j0", "std"):
        for nm, g0, g2 in STRING_POINTS:
            hi = eft_problem(s10, v10, lam, corner, {"g0": g0, "a3": A3_STRING}, ("g2", +1), svd_tol=3e-5)
            row: Dict[str, Any] = {"rows_kept": hi["rank"], "slice_g2_max": hi.get("value"), "slice_status": hi["status"], "string_g2": g2}
            for variant in (0, 1, 2):
                r = eft_problem(s10, v10, lam, corner, {"g0": g0, "g2": g2, "a3": A3_STRING}, None, 3e-5, return_cert=True, variant=variant)
                row["pinned_status"] = r["status"]
                if "exact" in r:
                    row.update({k: r["exact"][k] for k in ("certified_infeasible", "rel_margin", "n_fail")})
                    if r["exact"]["certified_infeasible"]:
                        break
            out[f"{corner}:{nm}"] = row
    return out


def probe_p2s_certificate_transfer() -> Dict[str, Any]:
    """Continuum robustness of the exclusion: certificates found on the ORIGINAL R=8 grid, re-checked exactly
    (same dual vector z, no re-solve) against an 8x denser heavy-mass grid extended to m2 = 2e4, J <= 80 and a
    4x denser/wider impact-parameter grid. A pass means the dual functional stays inside the dual cone on every
    relaxed spectral column, i.e. the exclusion is not an artefact of the original discretisation."""
    lam = pc.gn_mgap2_4d(pc.G_S_BENCHMARK, pc.V6_BENCHMARK)
    coarse = m2c._build_ir_smeared_system(R=8)
    fine = build_dense_system(8, 8, extend=True)
    v_c, _, _, _ = m2d._build_ir_rhs_and_floors(coarse, "SM_plus_GR", pc.M_GAP_BENCHMARK_GEV, pc.M_Z_GEV, lam)
    v_f, _, _, _ = m2d._build_ir_rhs_and_floors(fine, "SM_plus_GR", pc.M_GAP_BENCHMARK_GEV, pc.M_Z_GEV, lam)
    out: Dict[str, Any] = {
        "fine_grid": {"n_scalar_states": int(fine["C_sc"].shape[1]), "n_psd_blocks": int(fine["C_0p"].shape[1]),
                      "max_m2": float(max(m[1] for m in fine["sc_meta"])), "max_J": float(max(m[2] for m in fine["sc_meta"])),
                      "n_b_columns": int(sum(1 for m in fine["cp_meta"] if m[0] == "b_2x2"))},
        "rhs_vectors_identical": bool(np.array_equal(v_c, v_f)),
        "points": {},
    }
    for corner in ("no_j0", "std"):
        for nm, g0, g2 in STRING_POINTS:
            fixed = {"g0": g0, "g2": g2, "a3": A3_STRING}
            z = None
            for variant in (0, 1, 2):
                r = eft_problem(coarse, v_c, lam, corner, fixed, None, 1e-12, return_cert=True, variant=variant)
                if "exact" in r and r["exact"]["certified_infeasible"]:
                    z = r["_z_raw"]
                    break
            if z is None:
                out["points"][f"{corner}:{nm}"] = {"coarse_certified": False}
                continue
            A_f, b_f, sc_f, psd_f, nn_f = _pinned_raw_system(fine, v_f, lam, corner, fixed)
            ex = exact_farkas_check(A_f, b_f, z, sc_f, psd_f, nn_f, None)
            out["points"][f"{corner}:{nm}"] = {"coarse_certified": True, "fine_certified": ex["certified_infeasible"],
                                               "fine_rel_margin": ex["rel_margin"], "fine_n_fail": ex["n_fail"],
                                               "fine_fails_head": ex["fails_head"]}
    return out


def probe_p2s_grid_convergence(quick: bool) -> Dict[str, Any]:
    """Spectral-grid convergence of (a) the string-point g0 slice maximum g2_max and (b) module2d's own box bounds.

    The discretised spectrum is an inner approximation of the continuum, so every discrete upper bound can only
    grow under refinement. Separate relaxations of each truncation (impact-parameter sampling, spin cutoff, mass
    range) are run at the original density; the heavy-mass density is then doubled repeatedly. The continuum limit
    is estimated from the last two levels assuming the observed geometric convergence (ratio r = last/previous step).
    """
    lam = pc.gn_mgap2_4d(pc.G_S_BENCHMARK, pc.V6_BENCHMARK)
    pts = [STRING_POINTS[0], STRING_POINTS[2]]
    levels = [("x1", 1, ()), ("x1_b_in_range_4x", 1, ("b_in_range",)), ("x1_b_4x_to_600", 1, ("b",)),
              ("x1_J_to_80", 1, ("J",)), ("x1_m2_to_2e4", 1, ("m2",)), ("x2", 2, ()), ("x4", 4, ())]
    if not quick:
        levels += [("x8", 8, ()), ("x16", 16, ())]
    out: Dict[str, Any] = {"points": [p[0] for p in pts], "levels": {}}
    for lbl, dens, ext in levels:
        sd = m2c._build_ir_smeared_system(R=8) if (dens == 1 and not ext) else build_dense_system(8, dens, extend=ext)
        v, fl, _, _ = m2d._build_ir_rhs_and_floors(sd, "SM_plus_GR", pc.M_GAP_BENCHMARK_GEV, pc.M_Z_GEV, lam)
        row: Dict[str, Any] = {"n_scalar_states": int(sd["C_sc"].shape[1]), "n_psd_blocks": int(sd["C_0p"].shape[1])}
        for nm, g0, _g2 in pts:
            for corner in ("std", "no_j0"):
                res = {"status": "not solved", "value": None, "variant": None}
                for variant in (0, 1, 2):
                    hi = eft_problem(sd, v, lam, corner, {"g0": g0, "a3": A3_STRING}, ("g2", +1), variant=variant)
                    if "value" in hi:
                        res = {"status": hi["status"], "value": hi["value"], "variant": variant}
                        break
                    res["status"] = hi["status"]
                row[f"{nm}:{corner}:slice_g2_max"] = res
        if ext == () and dens in (1, 4, 16):
            for corner in ("std", "no_j0"):
                for obj, q in ((0, "g0_max"), (1, "g2_max")):
                    try:
                        r = m2d._solve_rescaled_sdp(sd, v, obj, True, lam, corner, fl, 1e-12, True)
                        row[f"box:{corner}:{q}"] = {"status": r["status"], "value": r["obj_phys"]}
                    except AssertionError as exc:
                        row[f"box:{corner}:{q}"] = {"status": "FAIL", "error": str(exc)[:80]}
        out["levels"][lbl] = row
    seq = [l for l in ("x1", "x2", "x4", "x8", "x16") if l in out["levels"]]
    out["extrapolation"] = {}
    for nm, _g0, g2 in pts:
        for corner in ("std", "no_j0"):
            key = f"{nm}:{corner}:slice_g2_max"
            vals = [out["levels"][l][key]["value"] for l in seq]
            if len(vals) >= 3 and all(v is not None for v in vals[-3:]):
                d1, d2 = vals[-2] - vals[-3], vals[-1] - vals[-2]
                r = d2 / d1 if d1 > 0 else float("nan")
                lim = vals[-1] + d2 * r / (1 - r) if 0 < r < 1 else float("nan")
                out["extrapolation"][key] = {"sequence": vals, "ratio_last": r, "continuum_estimate": lim,
                                             "string_g2": g2, "string_excess_over_continuum_pct": 100 * (g2 / lim - 1)}
    return out


def probe_p2s_module2b_benchmark() -> Dict[str, Any]:
    """The module2b benchmark point (VS tree + genus-1 shifts at g_s = 0.4711, a3 = 0) against the R = 8 island.

    Wave 12 reports it inside the R = 8 no_j0 g2 <= 3.7932 ceiling (a 1D statement). Here it is pinned in the full
    problem on the module2d grid; Clarabel's dual is checked in exact rationals on the raw system.
    """
    d = json.loads((P2_DIR / "module2d_results.json").read_text(encoding="utf-8"))
    g1 = next(r for r in d["genus1_moduli_and_L36"]["geometries"] if r["config"] == "Wave10_aniso_v6_3")["converged_L36"]
    gs = pc.G_S_BENCHMARK
    g0 = pc.VS_TREE_G0 + 2 * math.pi * g1["I_0"] * gs * gs
    g2 = pc.VS_TREE_G2 + 2 * math.pi * g1["I_E2"] * gs * gs
    lam = pc.gn_mgap2_4d(gs, pc.V6_BENCHMARK)
    sd = m2c._build_ir_smeared_system(R=8)
    v, _, _, _ = m2d._build_ir_rhs_and_floors(sd, "SM_plus_GR", pc.M_GAP_BENCHMARK_GEV, pc.M_Z_GEV, lam)
    out: Dict[str, Any] = {"g_s": gs, "point_g0_g2_a3": [g0, g2, 0.0], "claimed_1d_ceiling_R8_noj0_g2": 3.7932}
    for corner in ("std", "no_j0"):
        rec: Dict[str, Any] = {"statuses_tried": []}
        for variant in (0, 1, 2):
            r = eft_problem(sd, v, lam, corner, {"g0": g0, "g2": g2, "a3": 0.0}, None, 1e-12, return_cert=True, variant=variant)
            rec["statuses_tried"].append(r["status"])
            if r["status"] == "PrimalInfeasible":
                ex = r["exact"]
                rec.update({"variant": variant, "certified_infeasible": ex["certified_infeasible"], "n_fail": ex["n_fail"],
                            "rel_margin": ex["rel_margin"]})
                break
        hi = eft_problem(sd, v, lam, corner, {"g0": g0, "a3": 0.0}, ("g2", +1))
        rec["slice_g2_max"] = hi.get("value")
        rec["slice_status"] = hi["status"]
        if hi.get("value"):
            rec["excess_over_slice_max_pct"] = 100.0 * (g2 / hi["value"] - 1.0)
        out[corner] = rec
    return out


def probe_p2s_true_exit(quick: bool) -> Dict[str, Any]:
    """2D island exit coupling of the loop-shifted string trajectory vs the 1D (g2-only) exit claimed in module2b/2d.

    Computed on the original grid and (full mode) on the 8x heavy-mass grid, because the exit coupling is a
    difference of two O(1) numbers and the slice maximum moves by ~+9 % under refinement (see grid convergence).
    """
    d = json.loads((P2_DIR / "module2d_results.json").read_text(encoding="utf-8"))
    g1 = next(r for r in d["genus1_moduli_and_L36"]["geometries"] if r["config"] == "Wave10_aniso_v6_3")["converged_L36"]
    lam = pc.gn_mgap2_4d(pc.G_S_BENCHMARK, pc.V6_BENCHMARK)

    def point_fwb(gs: float) -> Tuple[float, float]:
        row = next(r for r in m2d._eval_fw_rows_for_point(gs, pc.V6_BENCHMARK) if r["branch"] == "4d_optical_hh")
        k = row["kernels"]["FW-B"]
        return k["g0"] + 2 * math.pi * g1["I_0"] * gs * gs, k["g2"] + 2 * math.pi * g1["I_E2"] * gs * gs

    def point_tree(gs: float) -> Tuple[float, float]:  # module2b trajectory: VS tree + genus-1 shifts, no broadening
        return pc.VS_TREE_G0 + 2 * math.pi * g1["I_0"] * gs * gs, pc.VS_TREE_G2 + 2 * math.pi * g1["I_E2"] * gs * gs

    out: Dict[str, Any] = {"I_0": g1["I_0"], "I_E2": g1["I_E2"], "claimed_noj0_g2_exit_gs_v6_3": {"R8": 0.7134, "R10": 0.7162},
                           "module2b_point_at_benchmark": list(point_tree(pc.G_S_BENCHMARK)), "grids": {}}
    for glbl, dens in ([("x1", 1)] if quick else [("x1", 1), ("x8", 8)]):
        sd = m2c._build_ir_smeared_system(R=8) if dens == 1 else build_dense_system(8, dens)
        v, _, _, _ = m2d._build_ir_rhs_and_floors(sd, "SM_plus_GR", pc.M_GAP_BENCHMARK_GEV, pc.M_Z_GEV, lam)
        res: Dict[str, Any] = {}
        for tname, point in (("4d_optical_hh/FW-B", point_fwb), ("VS_tree_plus_genus1_module2b", point_tree)):

            def excess(gs: float, corner: str) -> float:
                g0, g2 = point(gs)
                for variant in (0, 1, 2):
                    hi = eft_problem(sd, v, lam, corner, {"g0": g0, "a3": 0.0}, ("g2", +1), variant=variant)
                    if "value" in hi:
                        return g2 - hi["value"]
                return float("nan")

            tr: Dict[str, Any] = {}
            for corner in ("std", "no_j0"):
                lo, hi_ = 1e-3, pc.G_S_BENCHMARK
                e_lo, e_hi = excess(lo, corner), excess(hi_, corner)
                tr[corner] = {"excess_at_gs_0.001": e_lo, "excess_at_benchmark": e_hi}
                if e_lo < 0 < e_hi:
                    for _ in range(6 if quick else 10):
                        mid = 0.5 * (lo + hi_)
                        if excess(mid, corner) > 0:
                            hi_ = mid
                        else:
                            lo = mid
                    tr[corner]["exit_gs_2d"] = 0.5 * (lo + hi_)
                else:
                    tr[corner]["exit_gs_2d"] = 0.0 if e_lo >= 0 else None
            res[tname] = tr
        out["grids"][glbl] = res
    return out


# ----------------------------------------------------------------------------------------------
# Hygiene
# ----------------------------------------------------------------------------------------------
def probe_hygiene() -> Dict[str, Any]:
    proc = subprocess.run([sys.executable, str(REPO / "exploratory" / "wave12_synthesis" / "verify_wave12_hygiene.py")],
                          capture_output=True, text=True, env=_env(), cwd=str(REPO), timeout=900, check=False)
    tail = (proc.stdout + proc.stderr).strip().splitlines()[-1:] if (proc.stdout + proc.stderr).strip() else [""]
    diff = subprocess.run(["git", "-C", str(REPO), "diff", "--name-only", "origin/main..HEAD"], capture_output=True, text=True, check=True).stdout.split()
    return {
        "verify_wave12_hygiene_returncode_on_this_branch": proc.returncode,
        "verify_wave12_hygiene_last_line": tail[0][:200],
        "n_paths_origin_main_to_HEAD_outside_wave12": sum(1 for p in diff if not p.startswith("exploratory/wave12_")),
    }


# ----------------------------------------------------------------------------------------------
def run_pillar_scripts(quick: bool) -> Dict[str, Any]:
    out = {}
    for sub, script in (("pillar1", "probes_pillar1.py"), ("pillar2_analytic", "probes_pillar2_analytic.py"),
                        ("pillar3", "probes_pillar3.py"), ("pillar4", "probes_pillar4.py")):
        p = HERE / sub / script
        if not p.exists():
            out[sub] = {"status": "missing"}
            continue
        t0 = time.time()
        proc = subprocess.run([sys.executable, str(p)] + (["--quick"] if quick else []), capture_output=True, text=True,
                              env=_env(), cwd=str(p.parent), timeout=3600, check=False)
        out[sub] = {"returncode": proc.returncode, "seconds": round(time.time() - t0, 1), "stderr_tail": proc.stderr.strip()[-300:]}
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--only", default="gate0,datasets,p2sdp,hygiene")
    ap.add_argument("--merge", action="store_true", help="update sections of an existing results file instead of replacing it")
    args = ap.parse_args()
    only = set(args.only.split(","))
    out = OUT_JSON if not args.quick else HERE / "audit_probe_results_quick.json"
    res: Dict[str, Any] = {"quick": args.quick, "timings_sec": {}}
    if args.merge and out.exists():
        res = json.loads(out.read_text(encoding="utf-8"))
        res.setdefault("timings_sec", {})
    t_all = time.time()
    with tempfile.TemporaryDirectory(prefix="w13audit_") as td:
        tmp = Path(td)
        if "gate0" in only:
            t0 = time.time()
            res["g0_lean_compile"] = probe_g0_lean_compile(args.quick)
            res["g0_lean_linkage"] = probe_g0_lean_linkage()
            rg = _regen_gate0()
            res["g0_literal_consistency"] = probe_g0_literal_consistency(rg)
            res["g0_raw_exact_certificates"] = probe_g0_raw_exact(rg)
            res["g0_rounding_gaps"] = probe_g0_rounding_gaps(rg)
            res["g0_positive_control"] = probe_g0_positive_control(rg)
            if not args.quick:
                res["g0_lean_mutations"] = probe_g0_lean_mutations(tmp)
            res["timings_sec"]["gate0"] = round(time.time() - t0, 1)
        if "datasets" in only:
            t0 = time.time()
            res["datasets"] = probe_datasets(tmp)
            res["timings_sec"]["datasets"] = round(time.time() - t0, 1)
        if "p2sdp" in only:
            t0 = time.time()
            res["p2s_nesting"] = probe_p2s_nesting()
            res["p2s_svd_sweep"] = probe_p2s_svd_sweep(args.quick)
            res["p2s_island_membership"] = probe_p2s_island_membership(args.quick)
            res["p2s_exclusion_certificates"] = probe_p2s_exclusion_certificate()
            res["p2s_certificate_transfer"] = probe_p2s_certificate_transfer()
            res["p2s_grid_convergence"] = probe_p2s_grid_convergence(args.quick)
            res["p2s_true_exit"] = probe_p2s_true_exit(args.quick)
            res["timings_sec"]["p2sdp"] = round(time.time() - t0, 1)
        if "p2sdp" in only or "p2smod2b" in only:
            t0 = time.time()
            res["p2s_module2b_benchmark"] = probe_p2s_module2b_benchmark()
            res["timings_sec"]["p2s_module2b"] = round(time.time() - t0, 1)
        if "p2sexit" in only and "p2sdp" not in only:
            t0 = time.time()
            res["p2s_true_exit"] = probe_p2s_true_exit(args.quick)
            res["timings_sec"]["p2s_exit"] = round(time.time() - t0, 1)
        if "p2sdp" in only or "p2sr10" in only:
            t0 = time.time()
            res["p2s_r10_truncated_exclusion"] = probe_p2s_r10_truncated_exclusion()
            res["timings_sec"]["p2s_r10"] = round(time.time() - t0, 1)
        if "hygiene" in only:
            t0 = time.time()
            res["hygiene"] = probe_hygiene()
            res["timings_sec"]["hygiene"] = round(time.time() - t0, 1)
        if "pillars" in only:
            res["pillar_scripts"] = run_pillar_scripts(args.quick)
    res["timings_sec"]["total_last_invocation"] = round(time.time() - t_all, 1)
    raw = json.dumps(_jsonable(res), indent=1, allow_nan=False)
    assert BANNED not in raw.lower()
    out.write_text(raw + "\n", encoding="utf-8")
    print(f"wrote {out.name} in {res['timings_sec']['total_last_invocation']} s")


if __name__ == "__main__":
    main()
