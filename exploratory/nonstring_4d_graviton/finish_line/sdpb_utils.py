"""Shared Modal images, Volumes, and exact SDPB JSON PMP / z.txt runner for Wave 1 & Wave 2."""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import time
import uuid
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import modal

THIS_DIR = Path(__file__).resolve().parent
ART_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/nonstring-4d-graviton-finish-2026-11-29"
)

vol = modal.Volume.from_name("nonstring-4d-graviton-vol", create_if_missing=True)

base_sdpb_image = (
    modal.Image.from_registry("bootstrapcollaboration/sdpb:3.1.0-amd64")
    .run_commands(
        "apk add --no-cache python3 py3-pip py3-numpy py3-scipy",
        "pip3 install --no-cache-dir --break-system-packages mpmath sympy",
        "ln -sf /usr/bin/python3 /usr/local/bin/python",
    )
)

base_gpu_image = (
    modal.Image.debian_slim(python_version="3.12")
    .uv_pip_install("torch", "numpy", "scipy", "cvxpy", "clarabel", "mpmath", "matplotlib")
)


def attach_finish_line_utils(img: modal.Image) -> modal.Image:
    """Attach local helper modules without invalidating heavy Modal base image layers."""
    return img.add_local_file(
        str(THIS_DIR / "sdpb_utils.py"),
        remote_path="/root/sdpb_utils.py",
    )


sdpb_image = attach_finish_line_utils(base_sdpb_image)
gpu_image = attach_finish_line_utils(base_gpu_image)


def mpf_to_str(val: Any, digits: int = 100) -> str:
    import mpmath as mp
    if isinstance(val, (int,)):
        return str(val)
    with mp.workdps(max(digits + 10, mp.mp.dps)):
        x = mp.mpf(val)
        if x == 0:
            return "0"
        return mp.nstr(x, n=digits, strip_zeros=True)


def poly_to_str_list(coeffs: Sequence[Any], digits: int = 100) -> List[str]:
    out = [mpf_to_str(c, digits=digits) for c in coeffs]
    while len(out) > 1 and out[-1] == "0":
        out.pop()
    return out


def parse_sdpb_out_txt(txt: str) -> Dict[str, Any]:
    import mpmath as mp
    res: Dict[str, Any] = {}
    m_term = re.search(r'terminateReason\s*=\s*"([^"]+)"', txt)
    res["terminateReason"] = m_term.group(1) if m_term else "unknown"
    for key in (
        "primalObjective",
        "dualObjective",
        "dualityGap",
        "primalError",
        "dualError",
        "Solver runtime",
    ):
        pat = re.escape(key) + r"\s*=\s*([-+0-9.eE\s]+);"
        m = re.search(pat, txt)
        if m:
            s_val = re.sub(r"\s+", "", m.group(1))
            res[key] = s_val
            try:
                res[f"{key}_float"] = float(mp.mpf(s_val))
            except Exception:
                res[f"{key}_float"] = None
    return res


def parse_sdpb_vec_file(path: Path) -> List[Any]:
    import mpmath as mp
    if not path.exists():
        return []
    lines = [ln.strip() for ln in path.read_text().splitlines() if ln.strip()]
    if not lines:
        return []
    # SDPB writes header "N 1" or "N" on first line followed by N numbers (possibly wrapped).
    hdr = lines[0].split()
    try:
        n_expected = int(hdr[0])
        body_tokens = " ".join(lines[1:]).split()
        if len(body_tokens) >= n_expected:
            return [mp.mpf(tok) for tok in body_tokens[:n_expected]]
    except ValueError:
        pass
    tokens = " ".join(lines).replace("{", " ").replace("}", " ").replace(",", " ").split()
    return [mp.mpf(tok) for tok in tokens]


def run_sdpb_pmp(
    pmp: Dict[str, Any],
    precision: int = 256,
    n_procs: int = 8,
    max_iterations: int = 500,
    duality_gap_tol: str = "1e-30",
    primal_err_tol: str = "1e-30",
    dual_err_tol: str = "1e-30",
    find_primal_feasible: bool = False,
    find_dual_feasible: bool = False,
    detect_primal_jump: bool = False,
    detect_dual_jump: bool = False,
    extra_args: Optional[Sequence[str]] = None,
    keep_files: bool = False,
    tag: str = "sdpb",
    pmp_raw_json: Optional[str] = None,
    n_blocks_override: Optional[int] = None,
) -> Dict[str, Any]:
    """Write PMP JSON (or pre-serialized raw JSON string), convert via pmp2sdp, and solve with MPI sdpb."""
    t0 = time.time()
    work = Path(f"/tmp/{tag}_{uuid.uuid4().hex[:10]}")
    work.mkdir(parents=True, exist_ok=True)
    pmp_path = work / "pmp.json"
    sdp_dir = work / "sdp"
    out_dir = work / "out"

    if pmp_raw_json is not None:
        pmp_path.write_text(pmp_raw_json)
    else:
        with open(pmp_path, "w") as f:
            json.dump(pmp, f)

    try:
        p1 = subprocess.run(
            ["pmp2sdp", "-p", str(precision), "-i", str(pmp_path), "-o", str(sdp_dir)],
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )
        if p1.returncode != 0:
            return {
                "ok": False,
                "stage": "pmp2sdp",
                "rc": p1.returncode,
                "log": p1.stdout[-2000:],
                "elapsed_sec": time.time() - t0,
            }

        n_blocks = max(1, int(n_blocks_override) if n_blocks_override is not None else len(pmp.get("PositiveMatrixWithPrefactorArray", [])))
        eff_procs = max(1, min(int(n_procs), n_blocks, 8))

        cmd = [
            "mpirun", "--allow-run-as-root", "--oversubscribe", "-n", str(eff_procs),
            "sdpb",
            f"--precision={precision}",
            f"--sdpDir={sdp_dir}",
            f"--outDir={out_dir}",
            f"--maxIterations={max_iterations}",
            f"--dualityGapThreshold={duality_gap_tol}",
            f"--primalErrorThreshold={primal_err_tol}",
            f"--dualErrorThreshold={dual_err_tol}",
            "--writeSolution=x,y,z",
            "--noFinalCheckpoint",
            "--verbosity=1",
        ]
        if find_primal_feasible:
            cmd.append("--findPrimalFeasible")
        if find_dual_feasible:
            cmd.append("--findDualFeasible")
        if detect_primal_jump:
            cmd.append("--detectPrimalFeasibleJump")
        if detect_dual_jump:
            cmd.append("--detectDualFeasibleJump")
        if extra_args:
            cmd.extend(list(extra_args))

        p2 = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        out_txt_path = out_dir / "out.txt"
        out_txt = out_txt_path.read_text() if out_txt_path.exists() else ""
        parsed = parse_sdpb_out_txt(out_txt)
        z_vec = parse_sdpb_vec_file(out_dir / "z.txt")
        y_vec = parse_sdpb_vec_file(out_dir / "y.txt")
        x_vec = parse_sdpb_vec_file(out_dir / "x.txt")
        return {
            "ok": p2.returncode == 0 and bool(out_txt),
            "rc": p2.returncode,
            "eff_procs": eff_procs,
            "terminateReason": parsed.get("terminateReason", "unknown"),
            "primalObjective": parsed.get("primalObjective"),
            "dualObjective": parsed.get("dualObjective"),
            "primalObjective_float": parsed.get("primalObjective_float"),
            "dualObjective_float": parsed.get("dualObjective_float"),
            "dualityGap_float": parsed.get("dualityGap_float"),
            "primalError_float": parsed.get("primalError_float"),
            "dualError_float": parsed.get("dualError_float"),
            "z": z_vec,
            "y": y_vec,
            "x_len": len(x_vec),
            "pmp2sdp_out": p1.stdout[-2000:],
            "stdout_tail": p2.stdout[-4000:],
            "stdout_head": p2.stdout[:2500] if (p2.returncode != 0 or not out_txt) else "",
            "elapsed_sec": time.time() - t0,
        }
    finally:
        if not keep_files:
            shutil.rmtree(work, ignore_errors=True)


def select_indep_cols_modp(
    cols_frac_rows: Sequence[Sequence[Fraction]],
    n_fixed: int = 1,
) -> List[int]:
    """Exact rank-revealing column selection over prime field GF(2^61 - 1).

    `cols_frac_rows[col_idx]` is a list/sequence of Fractions representing that variable's
    flattened entries across all PMP polynomial coefficients and blocks.
    Keeps the first `n_fixed` columns fixed in the basis and returns indices `>= n_fixed`
    that strictly increase column rank (eliminating redundant/zero columns that trigger
    SDPB `check_normalized_Q_diagonal(): Q_ii = 0`).
    """
    if not cols_frac_rows:
        return []
    P = (1 << 61) - 1
    n_cols = len(cols_frac_rows)
    n_rows = len(cols_frac_rows[0])

    # Keep only rows that have at least one nonzero entry across all columns
    nz_rows = [r for r in range(n_rows) if any(cols_frac_rows[c][r] != 0 for c in range(n_cols))]
    if not nz_rows:
        return []

    def _to_modp(f: Fraction) -> int:
        if f == 0:
            return 0
        num = f.numerator % P
        if num == 0:
            return 0
        den = f.denominator % P
        if den == 0:
            raise ZeroDivisionError(f"Fraction denominator divisible by P={P}: {f}")
        return (num * pow(den, P - 2, P)) % P

    # Sparse row-reduced echelon elimination tracking pivot rows `{row_idx: (pivot_row_dict, inv_piv)}`
    basis: Dict[int, Dict[int, int]] = {}  # pivot_row_idx -> sparse reduced column dict

    def _reduce_and_insert(col_idx: int, force_check: bool = True) -> bool:
        vec: Dict[int, int] = {}
        for r_idx, orig_r in enumerate(nz_rows):
            v = _to_modp(cols_frac_rows[col_idx][orig_r])
            if v:
                vec[r_idx] = v
        # Eliminate existing pivots in order of pivot index stored
        for p_row, p_col in basis.items():
            coeff = vec.get(p_row, 0)
            if coeff:
                for k, pv in p_col.items():
                    nv = (vec.get(k, 0) - coeff * pv) % P
                    if nv:
                        vec[k] = nv
                    elif k in vec:
                        del vec[k]
        if not vec:
            return False
        # Pick smallest row index as new pivot and normalize to 1
        piv_r = min(vec.keys())
        inv_p = pow(vec[piv_r], P - 2, P)
        norm_vec = {k: (v * inv_p) % P for k, v in vec.items()}
        basis[piv_r] = norm_vec
        return True

    for c in range(min(n_fixed, n_cols)):
        _reduce_and_insert(c)

    kept: List[int] = []
    for c in range(n_fixed, n_cols):
        if _reduce_and_insert(c):
            kept.append(c)
    return kept
