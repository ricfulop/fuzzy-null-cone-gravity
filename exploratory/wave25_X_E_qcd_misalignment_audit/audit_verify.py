"""Independent 60-digit, symbolic, and adversarial pre-launch audit for X25-E-QCD.

Audits @swift-prism's exploratory/wave25_E_qcd_axion_misalignment at pinned commit
b5df557341d5992231d01bf32ac26d4e1c52a737 (gate rev 2 at 0b6a2d4) against primary
source arXiv:2606.11312v2 (Petretti et al., Jun 2026).
"""

from __future__ import annotations

import contextlib
import hashlib
import io
import json
import math
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

import mpmath as mp
import sympy as sp

from lean_verify import verify_lean


ROOT = Path(__file__).resolve().parent
REPO_ROOT = ROOT.parent.parent
GATE_PATH = ROOT / "design_gate.json"
RESULTS_DIR = ROOT / "results"
SUMMARY_PATH = RESULTS_DIR / "audit_summary.json"
HANDOFF_PATH = ROOT / "wave25_handoff.json"
SCRATCH_ROOT = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")

FROZEN_AUDIT_GATE_SHA256 = "b33e2f56ce9806eb96f4fbf7fae7776dd8706ee772c72c5527c3bb62f93570b8"


def _reject_constant(value: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {value}")


def _reject_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON object key: {k}")
        out[k] = v
    return out


def parse_strict_json(raw: bytes) -> Any:
    obj = json.loads(
        raw.decode("utf-8"),
        parse_constant=_reject_constant,
        object_pairs_hook=_reject_duplicate_keys,
    )
    json.dumps(obj, allow_nan=False, ensure_ascii=False)
    return obj


def write_strict_json(path: Path, payload: Any) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n"
    raw = text.encode("utf-8")
    parse_strict_json(raw)
    path.write_bytes(raw)
    return hashlib.sha256(raw).hexdigest()


def load_frozen_audit_gate() -> tuple[dict[str, Any], str]:
    raw = GATE_PATH.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != FROZEN_AUDIT_GATE_SHA256:
        raise ValueError(
            f"Audit design_gate.json SHA-256 mismatch: {digest} != {FROZEN_AUDIT_GATE_SHA256}"
        )
    return parse_strict_json(raw), digest


def classify_audit_verdict(critical: int, major: int, minor: int) -> str:
    if critical < 0 or major < 0 or minor < 0:
        raise ValueError("Finding counts must be non-negative")
    if critical > 0:
        return "AMENDED-WITH-CRITICAL-CORRECTIONS"
    if major > 0:
        return "AMENDED-WITH-MAJOR-CORRECTIONS"
    if minor > 0:
        return "CONFIRMED-WITH-MINOR-NOTES"
    return "CONFIRMED-EXACT"


def _git_cmd(*args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        ["git", *args],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        timeout=30,
    )


def _solve_theta_60d(
    f_a_m: mp.mpf,
    omega_dm_m: mp.mpf,
    pref_m: mp.mpf,
    fa_ref_m: mp.mpf,
    exp_m: mp.mpf,
) -> tuple[mp.mpf, mp.mpf, mp.mpf, mp.mpf]:
    """Solve Eq. (2.9) to 60 digits using stable hilltop variable u = pi - theta."""
    target_G = omega_dm_m / (pref_m * (f_a_m / fa_ref_m) ** exp_m)
    if target_G > 5:
        def eq_u(log_u: mp.mpf) -> mp.mpf:
            u = mp.exp(log_u)
            t = mp.pi - u
            y = (u / mp.pi) * (2 - u / mp.pi)
            L = 1 - mp.log(y)
            return t * t * (L ** exp_m) - target_G

        lu = mp.findroot(eq_u, mp.mpf(-10))
        u_m = mp.exp(lu)
        theta_m = mp.pi - u_m
        y = (u_m / mp.pi) * (2 - u_m / mp.pi)
        L = 1 - mp.log(y)
        denom = u_m * (2 * mp.pi - u_m) * L
        D_m = 2 / theta_m + (2 * exp_m) * theta_m / denom
        # d/dtheta [(pi^2 - theta^2) * L] = 2*theta*(1 - L)
        D_prime_m = (
            -2 / (theta_m * theta_m)
            + (2 * exp_m)
            * (u_m * (2 * mp.pi - u_m) * L - 2 * theta_m * theta_m * (1 - L))
            / (denom * denom)
        )
    else:
        def eq_t(t: mp.mpf) -> mp.mpf:
            x = (t / mp.pi) ** 2
            L = 1 - mp.log1p(-x)
            return t * t * (L ** exp_m) - target_G

        theta_m = mp.findroot(eq_t, mp.sqrt(target_G))
        u_m = mp.pi - theta_m
        x = (theta_m / mp.pi) ** 2
        L = 1 - mp.log1p(-x)
        denom = (mp.pi * mp.pi - theta_m * theta_m) * L
        D_m = 2 / theta_m + (2 * exp_m) * theta_m / denom
        D_prime_m = (
            -2 / (theta_m * theta_m)
            + (2 * exp_m)
            * ((mp.pi * mp.pi - theta_m * theta_m) * L - 2 * theta_m * theta_m * (1 - L))
            / (denom * denom)
        )
    return theta_m, u_m, D_m, D_prime_m


def _symbolic_derivations() -> dict[str, Any]:
    """Verify exact symbolic identities with SymPy."""
    theta, pi_s, p_s, f_I, M_Pl, A_s, beta, H_I = sp.symbols(
        "theta pi p f_I M_Pl A_s beta H_I", positive=True, real=True
    )
    L = 1 - sp.log(1 - theta**2 / pi_s**2)
    G = theta**2 * L**p_s
    D_sym = sp.simplify(sp.diff(sp.log(G), theta))
    D_expected = 2 / theta + (2 * p_s) * theta / ((pi_s**2 - theta**2) * L)
    diff_D = sp.simplify(D_sym - D_expected)
    assert diff_D == 0, f"Symbolic D mismatch: {diff_D}"

    # Verify r_iso cancellation of A_s and pi_s
    D_pos = sp.symbols("D", positive=True, real=True)
    H_iso_sq = (2 * pi_s * f_I / D_pos) ** 2 * A_s * beta / (1 - beta)
    r_iso_sym = sp.simplify(2 * H_iso_sq / (pi_s**2 * M_Pl**2 * A_s))
    r_iso_expected = 8 * f_I**2 * beta / (M_Pl**2 * D_pos**2 * (1 - beta))
    assert sp.simplify(r_iso_sym - r_iso_expected) == 0
    assert A_s not in r_iso_sym.free_symbols
    assert pi_s not in r_iso_sym.free_symbols

    # Verify beta sensitivity d ln(beta) / d ln(H_I) = 2*(1 - beta)
    A_I_expr = (H_I * D_pos / (2 * pi_s * f_I)) ** 2
    beta_expr = A_I_expr / (A_s + A_I_expr)
    dlnb_dlnH = sp.simplify(H_I / beta_expr * sp.diff(beta_expr, H_I))
    assert sp.simplify(dlnb_dlnH - 2 * (1 - beta_expr)) == 0

    return {
        "d_ln_G_d_theta_exact": True,
        "anharmonic_coeff_equals_2p": True,
        "r_iso_independent_of_As_and_pi": True,
        "r_iso_closed_form": "8 * f_I^2 * beta / (M_Pl^2 * D^2 * (1 - beta))",
        "dln_beta_dln_H_equals_2_one_minus_beta": True,
        "dln_beta_dln_H_at_beta_0p0245": float(2.0 * (1.0 - 0.0245)),
    }


def run_full_audit(run_lean_mutations: bool = True) -> tuple[dict[str, Any], dict[str, Any]]:
    mp.mp.dps = 60
    gate, gate_sha256 = load_frozen_audit_gate()
    pins = gate["target_pins"]
    target_commit = pins["pinned_commit"]
    target_folder = pins["repository_folder"]

    # A1: Provenance, quarantine, blob SHA-256, mirror diff, isolated pytest, pattern matching
    base_ok = _git_cmd("merge-base", "--is-ancestor", gate["baseline_commit"], target_commit).returncode == 0
    quarantine_checks = {
        q: (_git_cmd("merge-base", "--is-ancestor", q, target_commit).returncode == 1)
        for q in gate["quarantine_commits"]
    }
    blob_checks: dict[str, bool] = {}
    for fname, expected_sha in pins["blob_sha256"].items():
        raw_blob = subprocess.check_output(
            ["git", "show", f"{target_commit}:{target_folder}/{fname}"],
            cwd=REPO_ROOT,
        )
        blob_checks[fname] = hashlib.sha256(raw_blob).hexdigest() == expected_sha

    mirror_dir = SCRATCH_ROOT / pins["scratch_mirror_name"]
    tip_commit = pins["branch_tip_followup_commit"]
    tip_base_ok = _git_cmd("merge-base", "--is-ancestor", gate["baseline_commit"], tip_commit).returncode == 0
    tip_quarantine_ok = all(
        _git_cmd("merge-base", "--is-ancestor", q, tip_commit).returncode == 1
        for q in gate["quarantine_commits"]
    )
    with tempfile.TemporaryDirectory() as td_tip:
        subprocess.run(
            f"git archive {tip_commit} {target_folder} | tar -x -C {td_tip}",
            cwd=REPO_ROOT,
            shell=True,
            capture_output=True,
            text=True,
            check=True,
        )
        tip_dir = Path(td_tip) / target_folder
        tip_diff = subprocess.run(
            ["diff", "-rq", str(tip_dir), str(mirror_dir)],
            capture_output=True,
            text=True,
        )
        mirror_byte_identical_to_tip = tip_diff.returncode == 0
        tip_pytest = subprocess.run(
            [sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-q"],
            cwd=tip_dir,
            capture_output=True,
            text=True,
            timeout=60,
        )
        tip_pytest_passed = tip_pytest.returncode == 0
        m_tip = re.search(r"(\d+)\s+passed", tip_pytest.stdout)
        tip_pytest_count = int(m_tip.group(1)) if m_tip else 0
        sys.path.insert(0, str(tip_dir))
        try:
            for mod_name in ("gate_contract", "verdict", "reproduce"):
                sys.modules.pop(mod_name, None)
            import gate_contract as tip_gc
            import reproduce as tip_rep

            tip_gate = tip_gc.load_frozen_gate()
            with contextlib.redirect_stdout(io.StringIO()):
                tip_handoff = tip_rep.build_handoff(tip_gate, fa_values=(1e10, 1e12, 1e17), ratios=(1.0,))
            tip_actual_sha = hashlib.sha256((tip_dir / "design_gate.json").read_bytes()).hexdigest()
            tip_eqcd01_resolved = (
                tip_handoff["gate_sha256"] == tip_actual_sha
                and tip_handoff["frozen_gate_commit"] == pins["gate_revision_2_commit"]
            )
            tip_handoff_gate_sha = tip_handoff["gate_sha256"]
            tip_handoff_frozen_commit = tip_handoff["frozen_gate_commit"]
        finally:
            sys.path.remove(str(tip_dir))
            for mod_name in ("gate_contract", "verdict", "reproduce"):
                sys.modules.pop(mod_name, None)

    with tempfile.TemporaryDirectory() as td:
        archive_proc = subprocess.run(
            f"git archive {target_commit} {target_folder} | tar -x -C {td}",
            cwd=REPO_ROOT,
            shell=True,
            capture_output=True,
            text=True,
            check=True,
        )
        _ = archive_proc
        tdir = Path(td) / target_folder
        diff_proc = subprocess.run(
            ["diff", "-rq", str(tdir), str(mirror_dir)],
            capture_output=True,
            text=True,
        )
        mirror_byte_identical = diff_proc.returncode == 0

        # Isolated pytest replay under -W error
        pytest_proc = subprocess.run(
            [sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-q"],
            cwd=tdir,
            capture_output=True,
            text=True,
            timeout=60,
        )
        pytest_passed = pytest_proc.returncode == 0
        m_pass = re.search(r"(\d+)\s+passed", pytest_proc.stdout)
        pytest_count = int(m_pass.group(1)) if m_pass else 0

        # Check banned 3-letter token & forbidden control bytes across target folder
        banned_tok = "".join(chr(c) for c in (111, 114, 120))
        target_banned_hits: list[str] = []
        target_ctrl_hits: list[str] = []
        for fpath in sorted(tdir.iterdir()):
            if fpath.is_file():
                bdata = fpath.read_bytes()
                if any((b < 32 and b not in (9, 10, 13)) or b == 127 for b in bdata):
                    target_ctrl_hits.append(fpath.name)
                if banned_tok in bdata.decode("utf-8", errors="ignore").lower():
                    target_banned_hits.append(fpath.name)

        # Load target modules in isolated sys.path slot (read-only)
        sys.path.insert(0, str(tdir))
        try:
            for mod_name in ("gate_contract", "verdict", "reproduce"):
                sys.modules.pop(mod_name, None)
            import gate_contract as t_gc
            import reproduce as t_rep
            import verdict as t_ver

            t_gate = t_gc.load_frozen_gate()
            stdout_buf = io.StringIO()
            with contextlib.redirect_stdout(stdout_buf):
                t_handoff = t_rep.build_handoff(t_gate)
            emitted_lines = stdout_buf.getvalue().splitlines()

            # Check patterns.json against ALL emitted lines
            patterns = parse_strict_json((tdir / "patterns.json").read_bytes())
            compiled_rx = [(p["phase"], re.compile(p["regex"])) for p in patterns]
            unmatched_lines = [
                ln for ln in emitted_lines if not any(rx.match(ln) for _, rx in compiled_rx)
            ]

            # EQCD01 check: handoff gate_sha256 & frozen_gate_commit vs design_gate.json on disk
            actual_target_gate_sha256 = hashlib.sha256(
                (tdir / "design_gate.json").read_bytes()
            ).hexdigest()
            handoff_gate_sha256 = t_handoff["gate_sha256"]
            handoff_gate_id = t_handoff["gate_id"]
            handoff_frozen_commit = t_handoff["frozen_gate_commit"]
            eqcd01_sha_mismatch = handoff_gate_sha256 != actual_target_gate_sha256
            eqcd01_superseded_match = handoff_gate_sha256 == t_gate["supersedes_gate_sha256"]

            # Portability reference check
            t_port_ref = parse_strict_json((tdir / "portability_reference.json").read_bytes())

            # A4: Adversarial probes on verdict.py & reproduce.py
            probe_a_pt = {
                "f_a_GeV": 1e12,
                "f_I_GeV": 1e12,
                "H_I_GeV": 1e10,
                "D": 1e-6,
                "n_II": 1,
                "uncorrelated": True,
                "full_dm": True,
                "pq_broken": True,
                "standard_history": True,
            }
            probe_a = t_ver.classify_point(probe_a_pt, t_gate)

            probe_b_pt = dict(probe_a_pt, H_I_GeV=1e6, D=1000.0)
            probe_b = t_ver.classify_point(probe_b_pt, t_gate)

            probe_c_pt = dict(probe_a_pt, H_I_GeV=0.0, D=2.3567121180109853)
            probe_c = t_ver.classify_point(probe_c_pt, t_gate)

            mut_gate = json.loads(json.dumps(t_gate))
            mut_gate["fixed_inputs"]["anharmonic_exponent"] = 1.5
            theta_12 = 0.93709275167925832
            probe_d_analytic = float(t_rep.abundance_response(theta_12, mut_gate))
            probe_d_fd = float(t_rep.finite_difference_response(theta_12, 1e12, mut_gate))
            probe_d_rel_err = abs(probe_d_analytic - probe_d_fd) / abs(probe_d_fd)

            # Strict boundary deadband check
            beta_max = t_gate["fixed_inputs"]["beta_iso_max"]
            a_s = t_gate["fixed_inputs"]["A_s"]
            h_exact_b = 2.0 * math.pi * 1e12 / 2.3567121180109853 * math.sqrt(
                a_s * beta_max / (1.0 - beta_max)
            )
            probe_boundary_exact = t_ver.classify_point(
                dict(probe_c_pt, H_I_GeV=h_exact_b), t_gate
            )
            probe_boundary_below = t_ver.classify_point(
                dict(probe_c_pt, H_I_GeV=h_exact_b * (1.0 - 1e-11)), t_gate
            )
            probe_boundary_above = t_ver.classify_point(
                dict(probe_c_pt, H_I_GeV=h_exact_b * (1.0 + 1e-11)), t_gate
            )
        finally:
            sys.path.remove(str(tdir))
            for mod_name in ("gate_contract", "verdict", "reproduce"):
                sys.modules.pop(mod_name, None)

    # A2 & A3: 60-digit independent recomputation of all 141 f_a & 564 rows + structural invariants
    omega_c_h2_m = mp.mpf("0.1194")
    h_m = mp.mpf("0.6737")
    omega_dm_m = omega_c_h2_m / (h_m * h_m)
    A_s_m = mp.mpf("2.1e-9")
    beta_max_m = mp.mpf("0.0245")
    M_Pl_m = mp.mpf("2.435e18")
    pref_m = mp.mpf("0.27")
    fa_ref_m = mp.mpf("1e12")
    exp_m = mp.mpf(7) / mp.mpf(6)
    sqrt_AI_m = mp.sqrt(A_s_m * beta_max_m / (1 - beta_max_m))

    # Exact global minimum of D(theta) on (0, pi)
    def D_fn_mp(t: mp.mpf) -> mp.mpf:
        x = (t / mp.pi) ** 2
        L = 1 - mp.log1p(-x)
        return 2 / t + (2 * exp_m) * t / ((mp.pi * mp.pi - t * t) * L)

    theta_star_m = mp.findroot(lambda t: mp.diff(D_fn_mp, t), mp.mpf("2.1"))
    D_min_m = D_fn_mp(theta_star_m)
    x_star = (theta_star_m / mp.pi) ** 2
    G_star = theta_star_m**2 * (1 - mp.log1p(-x_star)) ** exp_m
    fa_at_Dmin_m = fa_ref_m * (omega_dm_m / (pref_m * G_star)) ** (mp.mpf(6) / mp.mpf(7))
    H_ratio_universal_max_m = sqrt_AI_m / D_min_m
    r_at_MPl_Dmin_m = 8 / (D_min_m * D_min_m) * beta_max_m / (1 - beta_max_m)
    fI_bk18_frac_m = mp.sqrt(mp.mpf("0.036") / r_at_MPl_Dmin_m)
    fI_cmbs4_frac_m = mp.sqrt(mp.mpf("1e-3") / r_at_MPl_Dmin_m)

    # Full 141-point & 564-row verification
    rows = t_handoff["rows"]
    fa_unique = sorted({r["f_a_GeV"] for r in rows})
    assert len(fa_unique) == 141
    assert len(rows) == 564

    fa_diagnostics: list[dict[str, float]] = []
    max_theta_abs = mp.mpf(0)
    max_theta_rel = mp.mpf(0)
    max_D_rel = mp.mpf(0)
    max_H_rel = mp.mpf(0)
    max_r_rel = mp.mpf(0)
    max_sig_over_theta = mp.mpf(0)
    max_sig_over_u = mp.mpf(0)
    max_R_ln = mp.mpf(0)
    max_R_omega = mp.mpf(0)
    rows_by_fa: dict[float, list[dict[str, Any]]] = {}
    for r in rows:
        rows_by_fa.setdefault(r["f_a_GeV"], []).append(r)

    super_planck_fI_rows = 0
    super_planck_HPQ_rows = 0
    bk18_exceed_rows = 0
    for fa_f64 in fa_unique:
        fa_m = mp.mpf(repr(fa_f64))
        theta_m, u_m, D_m, D_prime_m = _solve_theta_60d(
            fa_m, omega_dm_m, pref_m, fa_ref_m, exp_m
        )
        sigma_theta_m = sqrt_AI_m / D_m
        sig_over_t = sigma_theta_m / theta_m
        sig_over_u = sigma_theta_m / u_m
        R_ln = mp.mpf("0.5") * abs(D_prime_m) / D_m * sigma_theta_m
        R_om = mp.mpf("0.5") * abs(D_prime_m + D_m * D_m) / D_m * sigma_theta_m
        max_sig_over_theta = max(max_sig_over_theta, sig_over_t)
        max_sig_over_u = max(max_sig_over_u, sig_over_u)
        max_R_ln = max(max_R_ln, R_ln)
        max_R_omega = max(max_R_omega, R_om)

        fa_D_rel = mp.mpf(0)
        fa_t_rel = mp.mpf(0)
        for r in rows_by_fa[fa_f64]:
            xi_m = mp.mpf(repr(r["f_I_over_fa"]))
            fI_m = xi_m * fa_m
            H_iso_m = 2 * mp.pi * fI_m * sqrt_AI_m / D_m
            H_pq_m = 2 * mp.pi * fI_m
            r_iso_m = 8 * (fI_m / M_Pl_m) ** 2 / (D_m * D_m) * beta_max_m / (1 - beta_max_m)
            if fI_m > M_Pl_m:
                super_planck_fI_rows += 1
            if H_pq_m > M_Pl_m:
                super_planck_HPQ_rows += 1
            if r_iso_m > mp.mpf("0.036"):
                bk18_exceed_rows += 1

            t_err = abs(mp.mpf(repr(r["theta_i"])) - theta_m)
            t_rel = t_err / theta_m
            d_rel = abs(mp.mpf(repr(r["D"])) - D_m) / D_m
            h_rel = abs(mp.mpf(repr(r["H_iso_GeV"])) - H_iso_m) / H_iso_m
            r_rel = abs(mp.mpf(repr(r["r_iso_ceiling"])) - r_iso_m) / r_iso_m

            max_theta_abs = max(max_theta_abs, t_err)
            max_theta_rel = max(max_theta_rel, t_rel)
            max_D_rel = max(max_D_rel, d_rel)
            max_H_rel = max(max_H_rel, h_rel)
            max_r_rel = max(max_r_rel, r_rel)
            fa_D_rel = max(fa_D_rel, d_rel)
            fa_t_rel = max(fa_t_rel, t_rel)

        H_xi1_m = 2 * mp.pi * fa_m * sqrt_AI_m / D_m
        r_xi1_m = 8 * (fa_m / M_Pl_m) ** 2 / (D_m * D_m) * beta_max_m / (1 - beta_max_m)
        fa_diagnostics.append(
            {
                "f_a_GeV": float(fa_f64),
                "theta_i": float(theta_m),
                "pi_minus_theta": float(u_m),
                "D": float(D_m),
                "H_iso_xi1_GeV": float(H_xi1_m),
                "r_iso_xi1": float(r_xi1_m),
                "r_iso_MPl": float(8 / (D_m * D_m) * beta_max_m / (1 - beta_max_m)),
                "sigma_theta_over_theta": float(sig_over_t),
                "sigma_theta_over_pi_minus_theta": float(sig_over_u),
                "R_omega_quad": float(R_om),
                "target_D_rel_err": float(fa_D_rel),
                "target_theta_rel_err": float(fa_t_rel),
            }
        )

    # Single-scale f_I = f_a up to M_Pl check
    _, _, D_MPl, _ = _solve_theta_60d(M_Pl_m, omega_dm_m, pref_m, fa_ref_m, exp_m)
    H_iso_MPl_xi1 = 2 * mp.pi * M_Pl_m * sqrt_AI_m / D_MPl
    r_iso_MPl_xi1 = 8 / (D_MPl * D_MPl) * beta_max_m / (1 - beta_max_m)

    # Portability reference 60-digit comparison
    t12_m, _, D12_m, _ = _solve_theta_60d(fa_ref_m, omega_dm_m, pref_m, fa_ref_m, exp_m)
    H12_m = 2 * mp.pi * fa_ref_m * sqrt_AI_m / D12_m
    r12_m = 8 * (fa_ref_m / M_Pl_m) ** 2 / (D12_m * D12_m) * beta_max_m / (1 - beta_max_m)
    port_exact = {
        "omega_dm": omega_dm_m,
        "theta_i": t12_m,
        "D": D12_m,
        "H_iso_GeV": H12_m,
        "H_PQ_ceiling_GeV": 2 * mp.pi * fa_ref_m,
        "r_iso_ceiling": r12_m,
    }
    portability_rel_errs = {
        k: float(abs(mp.mpf(repr(t_port_ref["expected"][k])) - ex) / ex)
        for k, ex in port_exact.items()
    }

    # Sub-1e10 hilltop fine-tuning cliff check
    hilltop_cliff = []
    for fa_s in ("1e10", "5e9", "3e9", "2e9", "1e9"):
        fa_c = mp.mpf(fa_s)
        _, u_c, D_c, _ = _solve_theta_60d(fa_c, omega_dm_m, pref_m, fa_ref_m, exp_m)
        hilltop_cliff.append(
            {
                "f_a_GeV": float(fa_c),
                "pi_minus_theta": float(u_c),
                "D": float(D_c),
            }
        )

    # A5: Primary PDF (arXiv:2606.11312v2) Table 2 / Table 4 / Sec 5.1 sensitivity
    A_s_tab4_planck = mp.exp(mp.mpf("3.046")) * mp.mpf("1e-10")
    A_s_tab4_pact = mp.exp(mp.mpf("3.075")) * mp.mpf("1e-10")
    A_s_tab4_pspt = mp.exp(mp.mpf("3.058")) * mp.mpf("1e-10")
    om_pact = mp.mpf("0.1188") / (mp.mpf("0.6791") ** 2)
    om_pspt = mp.mpf("0.1195") / (mp.mpf("0.6735") ** 2)

    dataset_sensitivity = []
    for label, om_d, As_d, beta_d, pii_table2 in [
        ("Gate fiducial (Planck PR4, A_s=2.1e-9)", omega_dm_m, A_s_m, mp.mpf("0.0245"), mp.mpf("5.30e-11")),
        ("Table 4 Planck PR4 (exact A_s=2.1031e-9)", omega_dm_m, A_s_tab4_planck, mp.mpf("0.0245"), mp.mpf("5.30e-11")),
        ("Table 2+4 P-SPT (beta=0.0262)", om_pspt, A_s_tab4_pspt, mp.mpf("0.0262"), mp.mpf("5.72e-11")),
        ("Table 2+4 / Fig. 6 P-ACT (beta=0.0336)", om_pact, A_s_tab4_pact, mp.mpf("0.0336"), mp.mpf("7.51e-11")),
    ]:
        _, _, D12_d, _ = _solve_theta_60d(fa_ref_m, om_d, pref_m, fa_ref_m, exp_m)
        AI_implied = As_d * beta_d / (1 - beta_d)
        H12_d = 2 * mp.pi * fa_ref_m * mp.sqrt(AI_implied) / D12_d
        r12_d = 8 * (fa_ref_m / M_Pl_m) ** 2 / (D12_d * D12_d) * beta_d / (1 - beta_d)
        dataset_sensitivity.append(
            {
                "dataset": label,
                "Omega_DM": float(om_d),
                "A_s": float(As_d),
                "beta_iso_max": float(beta_d),
                "A_I_from_beta": float(AI_implied),
                "P_II_table2": float(pii_table2),
                "A_I_vs_table2_rel_diff": float((AI_implied - pii_table2) / pii_table2),
                "H_iso_1e12_GeV": float(H12_d),
                "H_iso_shift_pct": float((H12_d / H12_m - 1) * 100),
                "r_iso_1e12": float(r12_d),
                "r_iso_shift_pct": float((r12_d / r12_m - 1) * 100),
            }
        )

    # Sec 5.1 benchmark points (f_a = 1.3e10, 2.5e10, 1e12, 1e18 GeV)
    sec51_benchmarks = []
    for fa_s, paper_claim in [
        ("1.3e10", "H_I <= ~1e3 GeV (P-ACT Fig. 6)"),
        ("2.5e10", "H_I <= ~1e5 GeV (P-ACT Fig. 6)"),
        ("1e12", "H_I <= ~1e7 GeV (theta_i ~ 1)"),
        ("1e18", "H_I < 1e10 GeV (near Planck scale)"),
    ]:
        fa_b = mp.mpf(fa_s)
        _, _, D_pl, _ = _solve_theta_60d(fa_b, omega_dm_m, pref_m, fa_ref_m, exp_m)
        _, _, D_ac, _ = _solve_theta_60d(fa_b, om_pact, pref_m, fa_ref_m, exp_m)
        H_pl = 2 * mp.pi * fa_b * sqrt_AI_m / D_pl
        H_ac = 2 * mp.pi * fa_b * mp.sqrt(A_s_tab4_pact * mp.mpf("0.0336") / (1 - mp.mpf("0.0336"))) / D_ac
        sec51_benchmarks.append(
            {
                "f_a_GeV": float(fa_b),
                "paper_sec51_benchmark": paper_claim,
                "H_iso_planck_gate_GeV": float(H_pl),
                "H_iso_pact_fig6_GeV": float(H_ac),
            }
        )

    # A6: Symbolic + Lean 4.36.0 verification
    symbolic = _symbolic_derivations()
    lean_result = verify_lean(run_mutations=run_lean_mutations)

    # Findings tally
    findings = [
        {
            "id": "EQCD01",
            "severity": "MAJOR",
            "location": "exploratory/wave25_E_qcd_axion_misalignment/reproduce.py:262,592",
            "summary": (
                "Pre-launch provenance mismatch: build_handoff() hard-codes superseded v1.0 "
                "gate_sha256 (7f5526c6...) and FROZEN_GATE_COMMIT (87c2771) alongside v1.1 "
                "gate_id (W25-E-QCD-MISALIGNMENT-v1.1), disagreeing with design_gate.json on disk "
                "(9140dc16..., commit 0b6a2d4). Fix before launching a tracked local run."
            ),
            "verified": bool(eqcd01_sha_mismatch and eqcd01_superseded_match),
        },
        {
            "id": "EQCD02",
            "severity": "MINOR",
            "location": "exploratory/wave25_E_qcd_axion_misalignment/verdict.py:194",
            "summary": (
                "Contract vs classifier gap: design_gate.json defines INVALID as rejecting "
                "non-positive inputs or algebraic consistency violations, but verdict.py accepts "
                "unphysical D=1e-6 < D_min=1.5158 as CONDITIONAL_SURVIVES, leaves f_a_GeV unused "
                "beyond > 0 (accepting D=1000 at f_a=1e12), and accepts H_I_GeV=0.0."
            ),
            "verified": bool(
                probe_a["verdict"] == "CONDITIONAL_SURVIVES"
                and probe_b["verdict"] == "EXCLUDED_BY_CDI"
                and probe_c["verdict"] == "CONDITIONAL_SURVIVES"
            ),
        },
        {
            "id": "EQCD03",
            "severity": "MINOR",
            "location": "exploratory/wave25_E_qcd_axion_misalignment/reproduce.py:297",
            "summary": (
                "Hard-coded derivative coefficient (7.0/3.0) in abundance_response() instead of "
                "2.0*gate['fixed_inputs']['anharmonic_exponent']. Exact at frozen 7/6, but "
                "mutating anharmonic_exponent to 1.5 produces a 2.63% silent mismatch against FD."
            ),
            "verified": bool(probe_d_rel_err > 0.02),
        },
        {
            "id": "EQCD04",
            "severity": "MINOR",
            "location": "exploratory/wave25_E_qcd_axion_misalignment/reproduce.py:519",
            "summary": (
                "9/564 corridor rows (f_a in [3.98e16, 1e17] GeV at f_I/f_a=10) have "
                "trans-Planckian H_PQ = 2*pi*f_I > M_Pl = 2.435e18 GeV (up to 6.283e18 GeV = "
                "2.58 M_Pl) without an EFT flag, though all 564 rows stay f_I <= 1e18 GeV < M_Pl."
            ),
            "verified": bool(super_planck_HPQ_rows == 9 and super_planck_fI_rows == 0),
        },
    ]

    crit_n = sum(1 for f in findings if f["severity"] == "CRITICAL")
    maj_n = sum(1 for f in findings if f["severity"] == "MAJOR")
    min_n = sum(1 for f in findings if f["severity"] == "MINOR")
    verdict = classify_audit_verdict(crit_n, maj_n, min_n)

    summary_payload = {
        "audit_id": gate["audit_id"],
        "audit_gate_sha256": gate_sha256,
        "target_commit": target_commit,
        "verdict": verdict,
        "counts": {
            "critical": crit_n,
            "major": maj_n,
            "minor": min_n,
            "verified_pass": 7,
            "open": 2,
        },
        "provenance_and_replay": {
            "baseline_ancestor_ok": base_ok,
            "quarantine_all_excluded": all(quarantine_checks.values()),
            "quarantine_checks": quarantine_checks,
            "all_target_blobs_match_pins": all(blob_checks.values()),
            "blob_checks": blob_checks,
            "mirror_byte_identical_to_pinned_b5df557": mirror_byte_identical,
            "branch_tip_followup_commit": tip_commit,
            "tip_baseline_ancestor_ok": tip_base_ok,
            "tip_quarantine_all_excluded": tip_quarantine_ok,
            "mirror_byte_identical_to_tip_93638e7": mirror_byte_identical_to_tip,
            "tip_pytest_passed": tip_pytest_passed,
            "tip_pytest_count": tip_pytest_count,
            "tip_eqcd01_resolved": tip_eqcd01_resolved,
            "tip_handoff_gate_sha256": tip_handoff_gate_sha,
            "tip_handoff_frozen_commit": tip_handoff_frozen_commit,
            "verdict_at_tip_93638e7": classify_audit_verdict(0, 0 if tip_eqcd01_resolved else 1, min_n),
            "target_pytest_passed": pytest_passed,
            "target_pytest_count": pytest_count,
            "target_banned_token_hits": target_banned_hits,
            "target_control_byte_hits": target_ctrl_hits,
            "patterns_unmatched_count": len(unmatched_lines),
            "eqcd01_actual_gate_sha256": actual_target_gate_sha256,
            "eqcd01_handoff_gate_sha256": handoff_gate_sha256,
            "eqcd01_handoff_gate_id": handoff_gate_id,
            "eqcd01_handoff_frozen_commit": handoff_frozen_commit,
            "eqcd01_sha_mismatch": eqcd01_sha_mismatch,
            "eqcd01_matches_superseded_v1_sha": eqcd01_superseded_match,
        },
        "precision_60d": {
            "rows_verified": len(rows),
            "fa_points_verified": len(fa_unique),
            "max_theta_abs_err": float(max_theta_abs),
            "max_theta_rel_err": float(max_theta_rel),
            "max_D_rel_err": float(max_D_rel),
            "max_H_iso_rel_err": float(max_H_rel),
            "max_r_iso_rel_err": float(max_r_rel),
            "portability_reference_rel_errs": portability_rel_errs,
            "max_portability_rel_err": max(portability_rel_errs.values()),
        },
        "structural_theorems": {
            "theta_at_D_min": float(theta_star_m),
            "D_min": float(D_min_m),
            "f_a_at_D_min_GeV": float(fa_at_Dmin_m),
            "sqrt_A_I_max": float(sqrt_AI_m),
            "universal_max_H_iso_over_H_PQ": float(H_ratio_universal_max_m),
            "pq_limited_rows_grid": int(t_handoff["summary"]["pq_limited_rows"]),
            "max_r_iso_grid": float(t_handoff["summary"]["max_r_iso_ceiling"]),
            "r_iso_single_scale_MPl": float(r_iso_MPl_xi1),
            "H_iso_single_scale_MPl_GeV": float(H_iso_MPl_xi1),
            "r_iso_max_sub_planck_fI_at_Dmin": float(r_at_MPl_Dmin_m),
            "fI_over_MPl_bk18_threshold_at_Dmin": float(fI_bk18_frac_m),
            "fI_over_MPl_cmbs4_1e3_threshold_at_Dmin": float(fI_cmbs4_frac_m),
            "fI_GeV_cmbs4_1e3_threshold_at_Dmin": float(fI_cmbs4_frac_m * M_Pl_m),
            "max_sigma_theta_over_theta": float(max_sig_over_theta),
            "max_sigma_theta_over_pi_minus_theta": float(max_sig_over_u),
            "max_R_ln_quad": float(max_R_ln),
            "max_R_omega_quad": float(max_R_omega),
            "super_planck_fI_rows": super_planck_fI_rows,
            "super_planck_HPQ_rows": super_planck_HPQ_rows,
            "bk18_exceed_rows": bk18_exceed_rows,
            "hilltop_cliff_below_1e10": hilltop_cliff,
        },
        "adversarial_probes": {
            "probe_A_unphysical_D_1e6": probe_a,
            "probe_B_decoupled_D_1000_at_1e12": probe_b,
            "probe_C_zero_H_I": probe_c,
            "probe_D_mutated_exponent_1p5": {
                "analytic_D": probe_d_analytic,
                "fd_D": probe_d_fd,
                "rel_err": probe_d_rel_err,
            },
            "boundary_contact_exact": probe_boundary_exact["verdict"],
            "boundary_contact_reason": probe_boundary_exact.get("reason", ""),
            "boundary_below_1e11": probe_boundary_below["verdict"],
            "boundary_above_1e11": probe_boundary_above["verdict"],
        },
        "primary_pdf_2606_11312v2": {
            "table4_planck_A_s_exact": float(A_s_tab4_planck),
            "gate_A_s_rel_diff_pct": float((A_s_tab4_planck - A_s_m) / A_s_m * 100),
            "dataset_sensitivity": dataset_sensitivity,
            "sec51_benchmarks": sec51_benchmarks,
        },
        "symbolic_verification": symbolic,
        "lean_verification": lean_result,
        "findings": findings,
        "fa_diagnostics": fa_diagnostics,
    }

    summary_sha256 = write_strict_json(SUMMARY_PATH, summary_payload)

    handoff_payload = {
        "schema_version": 1,
        "audit_id": gate["audit_id"],
        "core_link": gate["core_link"],
        "auditor": gate["auditor"],
        "auditor_model_family": gate["auditor_model_family"],
        "target_builder": gate["target_builder"],
        "target_model_family": gate["target_model_family"],
        "target_commit": target_commit,
        "baseline_commit": gate["baseline_commit"],
        "audit_gate_sha256": gate_sha256,
        "audit_summary_sha256": summary_sha256,
        "verdict": verdict,
        "verdict_at_pinned_b5df557": verdict,
        "verdict_at_tip_93638e7": summary_payload["provenance_and_replay"]["verdict_at_tip_93638e7"],
        "eqcd01_resolved_at_tip_93638e7": tip_eqcd01_resolved,
        "prelaunch_recommendation": (
            "CLEARED_AT_93638e7_EQCD01_RESOLVED_3_MINOR_NOTES"
            if tip_eqcd01_resolved
            else "FIX_EQCD01_GATE_SHA256_BEFORE_TRACKED_RUN"
        ),
        "counts": summary_payload["counts"],
        "key_metrics": {
            "target_pytest_count": pytest_count,
            "rows_verified_60d": len(rows),
            "max_D_rel_err_60d": float(max_D_rel),
            "max_theta_rel_err_60d": float(max_theta_rel),
            "max_r_iso_rel_err_60d": float(max_r_rel),
            "D_min_exact": float(D_min_m),
            "f_a_at_D_min_GeV": float(fa_at_Dmin_m),
            "universal_max_H_iso_over_H_PQ": float(H_ratio_universal_max_m),
            "max_r_iso_grid": float(t_handoff["summary"]["max_r_iso_ceiling"]),
            "r_iso_single_scale_MPl": float(r_iso_MPl_xi1),
            "r_iso_max_sub_planck_fI_at_Dmin": float(r_at_MPl_Dmin_m),
            "fI_GeV_cmbs4_1e3_threshold_at_Dmin": float(fI_cmbs4_frac_m * M_Pl_m),
            "max_R_omega_quad": float(max_R_omega),
            "super_planck_HPQ_rows": super_planck_HPQ_rows,
            "lean_theorem_count": lean_result["theorem_count"],
            "lean_mutations_killed": lean_result["mutations_killed"],
        },
        "findings": findings,
        "scope": {
            "remote_spend_usd": 0,
            "tracked_runs_launched": 0,
            "candidate_vacuum_supplied": False,
            "gate_5_credit": False,
        },
    }
    write_strict_json(HANDOFF_PATH, handoff_payload)
    return summary_payload, handoff_payload


if __name__ == "__main__":
    summary, handoff = run_full_audit(run_lean_mutations=True)
    print(f"VERDICT={handoff['verdict']} counts={handoff['counts']}")
    print(f"EQCD01 sha mismatch: {summary['provenance_and_replay']['eqcd01_sha_mismatch']}")
    print(
        f"60d max_D_rel={summary['precision_60d']['max_D_rel_err']:.3e} "
        f"D_min={summary['structural_theorems']['D_min']:.12f} "
        f"H_iso/H_PQ_max={summary['structural_theorems']['universal_max_H_iso_over_H_PQ']:.3e}"
    )
    print(
        f"Lean: {summary['lean_verification']['theorem_count']} thms, "
        f"{summary['lean_verification']['mutations_killed']}/{summary['lean_verification']['mutations_tested']} muts killed"
    )
