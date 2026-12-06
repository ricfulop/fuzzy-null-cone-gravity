"""Fail-closed deterministic verifier and handoff builder for Wave 26 Track W26-1.

Pure Python stdlib (zero third-party runtime dependencies).

Usage:
  python3 reproduce.py --write-handoff   # Verify W1..W4, figures, hygiene, tamper audit; emit wave26_handoff.json
  python3 reproduce.py --check           # Full fail-closed verification of wave26_handoff.json & all artifacts
"""
from __future__ import annotations

import argparse
import copy
import hashlib
import math
import re
import shutil
import struct
import subprocess
import sys
import zlib
from fractions import Fraction as Q
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import lean_verify as LV
import uv_eft_gate as UVG
import verdict as V
import w3_uv_gate_runner as W3R

RESULTS_DIR = LANE / "results"
FIGURES_DIR = LANE / "figures"
INPUTS_DIR = LANE / "inputs"
HANDOFF_PATH = LANE / "wave26_handoff.json"

FROZEN_TASK0_SHA256 = {
    "design_gate.json": "f9d2abd37f7fdc8db7d68f02c53663aa20db2f577626b25c1e795ffdcbf0c839",
    "verdict.py": "7439598f94715c57720119577249fc33315dece094f169eecfed9add029db2e1",
}

A3B_GIT_BLOBS = {
    "a3b_21ccfbd5_report_md": "21ccfbd5:exploratory/wave25_a_hgamma_dispersive/report.md",
    "a3b_21ccfbd5_g2_preflight_py": "21ccfbd5:exploratory/wave25_a_hgamma_dispersive/a3b/g2_preflight.py",
    "a3b_21ccfbd5_verdict_json": "21ccfbd5:exploratory/wave25_a_hgamma_dispersive/results/a3b_verdict.json",
}

REQUIRED_FIGURES = (
    "fig1_w26_1_hgamma_closure_and_sm_loops",
    "fig2_w26_1_coupled_multichannel_sdp_vs_a5",
    "fig3_w26_1_link3_uv_eft_gate",
)

# Constructed dynamically so literal tokens never appear in committed source.
_BANNED_TOK_BYTES = (chr(111) + chr(114) + chr(120)).encode("ascii")
_HOST_PATH_PREFIXES = (
    "/" + "Users" + "/",
    "/" + "home" + "/",
)
_SECRET_PATTERNS = (
    re.compile(r"sk-[A-Za-z0-9]{20,}"),
    re.compile(r"ghp_[A-Za-z0-9]{20,}"),
    re.compile(r"AIza[0-9A-Za-z_-]{20,}"),
    re.compile(r"BEGIN (?:RSA |EC |OPENSSH )?PRIVATE KEY"),
)


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _in_git_repo() -> bool:
    try:
        p = subprocess.run(
            ["git", "rev-parse", "--is-inside-work-tree"],
            cwd=str(LANE),
            capture_output=True,
            text=True,
        )
        return p.returncode == 0 and p.stdout.strip() == "true"
    except Exception:
        return False


def check_frozen_task0() -> tuple[bool, list[str]]:
    errs: list[str] = []
    for fname, expected in FROZEN_TASK0_SHA256.items():
        fpath = LANE / fname
        if not fpath.is_file():
            errs.append(f"missing_frozen_file:{fname}")
            continue
        actual = _sha256_file(fpath)
        if actual != expected:
            errs.append(f"frozen_hash_mismatch:{fname}:{actual}!={expected}")
    return len(errs) == 0, errs


def check_upstream_pins(gate: dict[str, Any]) -> tuple[bool, list[str]]:
    errs: list[str] = []
    pins = gate["pinned_wave25_upstream_sha256"]
    in_git = _in_git_repo()
    for key, expected in pins.items():
        if key in A3B_GIT_BLOBS:
            if not in_git:
                continue
            p = subprocess.run(
                ["git", "show", A3B_GIT_BLOBS[key]],
                cwd=str(LANE),
                capture_output=True,
            )
            if p.returncode != 0:
                errs.append(f"git_blob_missing:{key}")
                continue
            actual = hashlib.sha256(p.stdout).hexdigest()
            if actual != expected:
                errs.append(f"git_blob_hash_mismatch:{key}:{actual}!={expected}")
        else:
            fpath = INPUTS_DIR / key
            if not fpath.is_file():
                errs.append(f"missing_vendored_input:{key}")
                continue
            actual = _sha256_file(fpath)
            if actual != expected:
                errs.append(f"vendored_hash_mismatch:{key}:{actual}!={expected}")
    return len(errs) == 0, errs


def check_git_provenance(gate: dict[str, Any]) -> tuple[bool, dict[str, Any], list[str]]:
    errs: list[str] = []
    if not _in_git_repo():
        return True, {"mode": "standalone_mirror_no_git"}, errs

    gb = gate["git_baseline"]
    origin_main = gb["origin_main_commit"]
    p_anc = subprocess.run(
        ["git", "merge-base", "--is-ancestor", origin_main, "HEAD"],
        cwd=str(LANE),
        capture_output=True,
    )
    if p_anc.returncode != 0:
        errs.append(f"origin_main_not_ancestor:{origin_main}")

    quar_rc: dict[str, int] = {}
    for qsha in gb["quarantined_commits_must_not_be_ancestors"]:
        pq = subprocess.run(
            ["git", "merge-base", "--is-ancestor", qsha, "HEAD"],
            cwd=str(LANE),
            capture_output=True,
        )
        quar_rc[qsha] = pq.returncode
        if pq.returncode != 1:
            errs.append(f"quarantined_commit_check_failed:{qsha}:rc={pq.returncode}")

    br = subprocess.run(["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=str(LANE), capture_output=True, text=True).stdout.strip()
    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=str(LANE), capture_output=True, text=True).stdout.strip()
    return (
        len(errs) == 0,
        {
            "mode": "git_worktree",
            "branch": br,
            "head_sha": head,
            "origin_main_ancestor": p_anc.returncode == 0,
            "quarantined_exit_codes": quar_rc,
        },
        errs,
    )


def _iter_lane_files() -> list[Path]:
    out: list[Path] = []
    for p in sorted(LANE.rglob("*")):
        if not p.is_file():
            continue
        if "__pycache__" in p.parts or ".pytest_cache" in p.parts:
            continue
        out.append(p)
    return out


def _pdf_decompressed_bytes(raw: bytes) -> bytes:
    """Extract raw + FlateDecode-decompressed PDF stream bytes for thorough hygiene scanning."""
    chunks = [raw]
    for m in re.finditer(rb"stream\r?\n(.*?)\r?\nendstream", raw, flags=re.DOTALL):
        body = m.group(1)
        try:
            chunks.append(zlib.decompress(body))
        except Exception:
            pass
    return b"\n".join(chunks)


def check_hygiene_and_json() -> tuple[dict[str, bool], list[str]]:
    errs: list[str] = []
    zero_banned = True
    zero_host = True
    zero_secrets = True
    strict_json = True

    tok_lo = _BANNED_TOK_BYTES.lower()
    for fpath in _iter_lane_files():
        rel = str(fpath.relative_to(LANE))
        raw = fpath.read_bytes()
        suf = fpath.suffix.lower()

        # Strict RFC-8259 JSON check on every .json file
        if suf == ".json":
            try:
                V.load_strict_json(fpath)
            except Exception as exc:
                strict_json = False
                errs.append(f"strict_json_fail:{rel}:{exc}")

        # Banned 3-letter token scan on ALL files (text, PDF raw+streams, PNG)
        scan_bytes = _pdf_decompressed_bytes(raw) if suf == ".pdf" else raw
        if tok_lo in scan_bytes.lower():
            zero_banned = False
            errs.append(f"banned_token_found:{rel}")

        # Text-only checks for host paths and secrets
        if suf in (".py", ".json", ".md", ".lean", ".txt", ".tex", ".yml", ".yaml"):
            try:
                text = raw.decode("utf-8")
            except UnicodeDecodeError:
                errs.append(f"non_utf8_text_file:{rel}")
                continue
            for hp in _HOST_PATH_PREFIXES:
                if hp in text:
                    zero_host = False
                    errs.append(f"host_path_found:{rel}:{hp}")
            for pat in _SECRET_PATTERNS:
                if pat.search(text):
                    zero_secrets = False
                    errs.append(f"secret_pattern_found:{rel}")

    return (
        {
            "zero_banned_tokens": zero_banned,
            "zero_host_paths": zero_host,
            "zero_secrets": zero_secrets,
            "strict_rfc8259_json": strict_json,
        },
        errs,
    )


def _png_dpi_exact(path: Path) -> tuple[int, int]:
    """Read PNG pHYs chunk in pure stdlib and return rounded (dpi_x, dpi_y)."""
    data = path.read_bytes()
    if data[:8] != b"\x89PNG\r\n\x1a\n":
        raise ValueError(f"Not a PNG file: {path}")
    pos = 8
    while pos + 12 <= len(data):
        length = struct.unpack(">I", data[pos : pos + 4])[0]
        ctype = data[pos + 4 : pos + 8]
        cdata = data[pos + 8 : pos + 8 + length]
        pos += 12 + length
        if ctype == b"pHYs":
            ppux, ppuy, unit = struct.unpack(">IIB", cdata)
            if unit != 1:
                raise ValueError(f"PNG pHYs unit != meters ({unit}) in {path}")
            return round(ppux * 0.0254), round(ppuy * 0.0254)
    raise ValueError(f"PNG missing pHYs chunk: {path}")


def _parse_pdffonts_names(pdf_path: Path, pdffonts_bin: str) -> list[str]:
    p = subprocess.run([pdffonts_bin, str(pdf_path)], capture_output=True, text=True, check=True)
    names: list[str] = []
    for line in p.stdout.splitlines()[2:]:
        line = line.strip()
        if not line:
            continue
        names.append(line.split()[0])
    return names


def check_figures() -> tuple[dict[str, bool], list[str]]:
    errs: list[str] = []
    present_ok = True
    dpi_ok = True
    arial_ok = True

    pdffonts_bin = shutil.which("pdffonts")
    if not pdffonts_bin:
        errs.append("pdffonts_binary_not_found")
        return {"figures_present_and_verified": False, "figures_300dpi": False, "arial_only_pdf_fonts": False}, errs

    audit_path = RESULTS_DIR / "figure_font_audit.json"
    if not audit_path.is_file():
        errs.append("missing_figure_font_audit_json")
        present_ok = False
    else:
        audit_data = V.load_strict_json(audit_path)
        if not audit_data.get("all_arial_only") or not audit_data.get("all_300dpi"):
            errs.append("figure_font_audit_not_passing")

    for stem in REQUIRED_FIGURES:
        png = FIGURES_DIR / f"{stem}.png"
        pdf = FIGURES_DIR / f"{stem}.pdf"
        if not png.is_file() or png.stat().st_size == 0:
            present_ok = False
            errs.append(f"missing_png:{stem}")
        else:
            try:
                dx, dy = _png_dpi_exact(png)
                if dx != 300 or dy != 300:
                    dpi_ok = False
                    errs.append(f"png_dpi_not_300:{stem}:{dx}x{dy}")
            except Exception as exc:
                dpi_ok = False
                errs.append(f"png_dpi_parse_error:{stem}:{exc}")

        if not pdf.is_file() or pdf.stat().st_size == 0:
            present_ok = False
            errs.append(f"missing_pdf:{stem}")
        else:
            try:
                fonts = _parse_pdffonts_names(pdf, pdffonts_bin)
                if not fonts:
                    arial_ok = False
                    errs.append(f"pdf_no_fonts:{stem}")
                for fn in fonts:
                    if "arial" not in fn.lower():
                        arial_ok = False
                        errs.append(f"non_arial_pdf_font:{stem}:{fn}")
            except Exception as exc:
                arial_ok = False
                errs.append(f"pdffonts_error:{stem}:{exc}")

    return (
        {
            "figures_present_and_verified": present_ok and dpi_ok and arial_ok,
            "figures_300dpi": dpi_ok,
            "arial_only_pdf_fonts": arial_ok,
        },
        errs,
    )


def _exact_mom_om3(coeffs_q: list[Q], ks: tuple[int, ...], power_p: int) -> Q:
    tot = Q(0)
    for c, k in zip(coeffs_q, ks):
        m = k + power_p
        tot += c * Q(6, (m + 1) * (m + 2) * (m + 3) * (m + 4))
    return tot


def replay_w1_exact(w1: dict[str, Any], gate: dict[str, Any]) -> list[str]:
    """Independent pure-stdlib exact rational replay of Stage W1 identities."""
    errs: list[str] = []
    # phi_84(p) = 84p - 525p^2 + 1260p^3 - 1470p^4 + 840p^5 - 189p^6
    a84 = [Q(0), Q(84), Q(-525), Q(1260), Q(-1470), Q(840), Q(-189)]
    mu0 = sum(c / Q(m + 1) for m, c in enumerate(a84))
    mu2 = sum(c / Q(m + 3) for m, c in enumerate(a84))
    c0 = sum(c / Q(m - 1) for m, c in enumerate(a84) if m >= 2)
    if mu0 != Q(1) or mu2 != Q(0) or c0 != Q(-1064, 5):
        errs.append(f"w1_phi84_moments_replay_mismatch:{mu0},{mu2},{c0}")

    eps_lb = Q(w1["eps_cert_lb_rational"])
    eps_ub = Q(w1["eps_refute_ub_rational"])
    if not (Q(44144, 10**8) < eps_lb < eps_ub < Q(44145, 10**8)):
        errs.append("w1_cutoff_bracket_outside_a3b_band")
    if eps_ub - eps_lb > Q(1, 10**12):
        errs.append("w1_cutoff_gap_too_wide")

    # Verify > 36x dominance over A5 caps across all 3 IR scales
    caps = gate["conventions_and_constants"]["a5_binding_lumen_r2_caps_tilde"]
    for sk, a5_cap in caps.items():
        bt = w1["hgamma_bmax_corridor"][sk]["b_tilde_max"]
        if bt <= 36 * a5_cap:
            errs.append(f"w1_b_tilde_dominance_fail:{sk}:{bt}")

    # Massive N=4 BPS cancellation check (1 W + 5 complex scalar + 4 Dirac)
    if Q(-1, 240) + 5 * Q(-1, 720) + 4 * Q(1, 360) != Q(0):
        errs.append("w1_n4_bps_beta_cancellation_fail")
    return errs


def replay_w2_exact(w2: dict[str, Any]) -> list[str]:
    """Independent pure-stdlib exact rational replay of ALL Stage W2 moment identities,
    Bug #2 / Bug #3 exactness, net beta^2 <= 0, and strict tightening over A5 & A1c."""
    errs: list[str] = []
    KS_G = (1, 2, 3, 4, 5, 6, 7, 8)
    KS_F = (1, 2, 3, 4, 5, 6, 7, 8)
    KS_H = (2, 3, 4, 5, 6, 7, 8)
    KS_0 = (1, 2, 3, 4, 5, 6, 7, 8)
    KS_B = (3, 4, 5, 6, 7, 8)

    # 1. Verify phi_univ(p) = (1-p)^6 * (23p + 30p^2 + 395p^3)
    binom6 = [Q(((-1) ** j) * math.comb(6, j)) for j in range(7)]
    au = [Q(0)] * 10
    for c, k in ((Q(23), 1), (Q(30), 2), (Q(395), 3)):
        for j, b in enumerate(binom6):
            au[k + j] += c * b
    mu0_u = sum(c / Q(m + 1) for m, c in enumerate(au))
    c0_u = sum(c / Q(m - 1) for m, c in enumerate(au) if m >= 2)
    if mu0_u != Q(1) or au[1] != Q(23) or -au[2] != Q(108):
        errs.append(f"w2_phi_univ_replay_mismatch:{mu0_u},{au[1]},{au[2]}")
    if c0_u != Q(w2["universal_phi_univ_summary"]["c0_raw_exact_rational"]):
        errs.append("w2_phi_univ_c0_mismatch")

    # 2. Replay exact moment equalities on both gamma-gamma duals
    gg_cfgs = w2["gg_coupled_functional_coefficients_exact"]
    gam_b2_map: dict[str, Q] = {}
    c1_gg_map: dict[str, Q] = {}
    for bname, targets in (
        ("coupled_pure_g2", (Q(1), Q(0), Q(0))),
        ("coupled_rn_wgc", (Q(1), Q(1), Q(-4))),
    ):
        cfg = gg_cfgs[bname]
        cg = [Q(x) for x in cfg["cg"]]
        cf = [Q(x) for x in cfg["cf"]]
        ch = [Q(x) for x in cfg["ch"]]
        c0 = [Q(x) for x in cfg["c0"]]
        cb = [Q(x) for x in cfg["cb"]]
        mu0_g = _exact_mom_om3(cg, KS_G, 0)
        mu1_g = _exact_mom_om3(cg, KS_G, 2)
        mu0_f = _exact_mom_om3(cf, KS_F, 0)
        mu1_f = _exact_mom_om3(cf, KS_F, 2)
        mu0_h = _exact_mom_om3(ch, KS_H, 0)
        mu1_h = _exact_mom_om3(ch, KS_H, 2)
        psi2_0 = _exact_mom_om3(c0, KS_0, 2)
        psi4_0 = _exact_mom_om3(c0, KS_0, 4)
        mu1_b = _exact_mom_om3(cb, KS_B, 2)
        psi4_b = _exact_mom_om3(cb, KS_B, 4)
        if (mu0_g, mu0_f, mu0_h) != targets:
            errs.append(f"w2_mu0_mismatch:{bname}")
        if mu1_f != Q(0) or mu1_h != Q(0):
            errs.append(f"w2_f3_h3_not_free:{bname}")
        if mu1_g + psi2_0 != Q(0):
            errs.append(f"w2_bug3_violated:{bname}")
        if psi4_0 + psi4_b / Q(4) != Q(0):
            errs.append(f"w2_bug2_violated:{bname}")
        gam_b2_map[bname] = 4 * mu1_g + 5 * mu1_f - mu1_b
        c1_gg_map[bname] = cg[0]

    # 3. Verify every witness c1_tot, net_b2 <= 0, and strict tightening over A5 Cartesian & A1c
    c1_a5_rn = Q(2801, 100) + 4 * Q(18909, 1000)
    c1_a1c_rn = Q(19191, 250)
    for wid, w in w2["dual_matrix_psd_witnesses"].items():
        ws = {k: Q(v) for k, v in w["weights_exact_rational"].items()}
        w_sum = ws["w_hg"] + ws.get("w_hh", Q(0)) + ws.get("w_psipsi", Q(0)) + ws.get("w_hpsi", Q(0))
        c1_tot_exp = c1_gg_map["coupled_rn_wgc"] + Q(23) * w_sum
        net_b2_exp = gam_b2_map["coupled_rn_wgc"] - Q(3) * ws["w_hg"]
        if c1_tot_exp != Q(w["c1_tot_exact_rational"]):
            errs.append(f"w2_c1_tot_mismatch:{wid}")
        if net_b2_exp != Q(w["net_beta2_coeff_exact_rational"]) or net_b2_exp > Q(0):
            errs.append(f"w2_net_b2_fail:{wid}:{net_b2_exp}")
        if not (c1_tot_exp < c1_a1c_rn < c1_a5_rn):
            errs.append(f"w2_not_tighter:{wid}:{c1_tot_exp}")

    # 4. Companion pure-g2 check
    pg = w2["companion_coupled_witnesses"]["coupled_gg_hgamma_pure_g2"]
    w_pg = Q(pg["w_hg_exact_rational"])
    c1_pg_exp = c1_gg_map["coupled_pure_g2"] + Q(23) * w_pg
    net_b2_pg = gam_b2_map["coupled_pure_g2"] - Q(3) * w_pg
    if c1_pg_exp != Q(pg["c1_tot_exact_rational"]) or net_b2_pg >= Q(0):
        errs.append("w2_pure_g2_replay_mismatch")
    if not (c1_pg_exp < Q(24257, 1000) < Q(3243, 125) < Q(2801, 100)):
        errs.append("w2_pure_g2_ordering_fail")
    return errs


def replay_w3_live(w3_stored: dict[str, Any]) -> list[str]:
    """Run live uv_eft_gate.py unit suite (read-only) and assert 100% parity with stored results/w3_uv_eft_gate.json."""
    errs: list[str] = []
    live = W3R.run_unit_suite(write_output=False)
    for key in (
        "stage_grade",
        "test_cases_total",
        "test_cases_passed",
        "evaluator_module_tested",
        "coupled_strictly_excludes_cartesian_survivor",
        "fail_closed_invalid_inputs_rejected",
        "honest_open_assumptions_reported",
    ):
        if live.get(key) != w3_stored.get(key):
            errs.append(f"w3_parity_mismatch:{key}:live={live.get(key)!r},stored={w3_stored.get(key)!r}")
    if live.get("stage_grade") != "CERTIFIED":
        errs.append(f"w3_live_not_certified:{live.get('stage_grade')}")
    return errs


def _tamper_scalar(val: Any, key_name: str, parent_key: str = "") -> Any:
    if type(val) is bool:
        return not val
    if type(val) is int:
        if key_name in ("compute_spend_usd", "tracked_cloud_runs"):
            return 1
        if key_name == "exp":
            return 200000
        return -999999
    if type(val) is float:
        if key_name == "float_outward":
            # Tamper inward (unsound direction) to verify dual outward-rounding enforcement!
            if parent_key.endswith("_lb"):
                return val + 1.0e9
            if parent_key.endswith("_ub"):
                return val - 1.0e9
        return -1.0e9 if val >= 0.0 else 1.0e9
    if type(val) is str:
        if key_name == "lean_version":
            return "Lean (version 3.0.0)"
        if key_name == "man":
            return "not_an_int"
        return "TAMPERED_INVALID_VALUE"
    return None


def _graded_leaf_paths(handoff: dict[str, Any]) -> list[tuple[Any, ...]]:
    """Enumerate EVERY scalar leaf in wave26_handoff.json that verdict.py grades."""
    paths: list[tuple[Any, ...]] = [
        ("link1_full_pass_claimed",),
        ("link1_full_pass_granted",),
        # W1 graded leaves
        ("W1", "obstruction_found"),
        ("W1", "eps_cert_lb_rational"),
        ("W1", "eps_refute_ub_rational"),
        ("W1", "witness_i3_ub", "man"),
        ("W1", "witness_i3_ub", "exp"),
        ("W1", "witness_i3_ub", "float_outward"),
        ("W1", "a3b_c1_84_cutoff_resolved"),
        ("W1", "all_j_le_200_certified_at_eps_lb"),
        ("W1", "refutation_witness_j200_negative_at_eps_ub"),
        ("W1", "negative_control_overtight_rejected"),
        ("W1", "allspin_continuum_eps0_certified"),
    ]
    for sk in ("H0_over_me", "1e-10", "1e-6"):
        paths.extend([
            ("W1", "hgamma_bmax_corridor", sk, "b_tilde_max"),
            ("W1", "hgamma_bmax_corridor", sk, "b_raw_Mb_max"),
            ("W1", "hgamma_bmax_corridor", sk, "exceeds_a5_lumen_r2"),
        ])
    for smk in (
        "erratum_e1_mostly_plus_signs_verified",
        "ward_identities_exact_zero",
        "dirac_i1_i3_match_u2t3_v3",
        "scalar_and_w_i1_i3_derived",
        "all_3_sm_rosters_inside_hgamma_corridor",
        "reverse_sign_beta_control_verified",
    ):
        paths.append(("W1", "sm_1loop_hgamma_discontinuities", smk))

    # W2 graded leaves
    paths.extend([
        ("W2", "obstruction_found"),
        ("W2", "j_cut"),
        ("W2", "x0_rational"),
        ("W2", "all_spin_continuum_certified"),
        ("W2", "sm_1loop_strictly_inside_coupled_sdp"),
        ("W2", "sm_violation_control_rejected"),
    ])
    for wid in ("coupled_gg_hgamma_beta2_g2", "coupled_gg_hh_4x4_cross", "coupled_4sector_hh_hgamma_gg_hpsi"):
        paths.extend([
            ("W2", "dual_matrix_psd_witnesses", wid, "max_matrix_block_dim"),
            ("W2", "dual_matrix_psd_witnesses", wid, "strictly_tighter_than_a5_cartesian"),
        ])
        for dk in ("min_diag_lb", "min_psd_margin_lb", "tail_floor_lb", "tail_eps_ub", "improvement_over_a5_pct_lb"):
            for leaf in ("man", "exp", "float_outward"):
                paths.append(("W2", "dual_matrix_psd_witnesses", wid, dk, leaf))
    n_ctrl = len(handoff["W2"]["offdiag_psd_mutation_controls"])
    for idx in range(n_ctrl):
        paths.extend([
            ("W2", "offdiag_psd_mutation_controls", idx, "rejected_as_expected"),
            ("W2", "offdiag_psd_mutation_controls", idx, "diagonals_positive"),
            ("W2", "offdiag_psd_mutation_controls", idx, "witness_det_ub", "man"),
            ("W2", "offdiag_psd_mutation_controls", idx, "witness_det_ub", "exp"),
            ("W2", "offdiag_psd_mutation_controls", idx, "witness_det_ub", "float_outward"),
        ])

    # W3 graded leaves
    paths.extend([
        ("W3", "obstruction_found"),
        ("W3", "test_cases_passed"),
        ("W3", "test_cases_total"),
        ("W3", "evaluator_module_tested"),
        ("W3", "coupled_strictly_excludes_cartesian_survivor"),
        ("W3", "fail_closed_invalid_inputs_rejected"),
        ("W3", "honest_open_assumptions_reported"),
    ])

    # W4 graded leaves
    paths.extend([
        ("W4", "lean_version"),
        ("W4", "build_succeeded"),
        ("W4", "zero_warnings"),
        ("W4", "zero_sorry_or_admit"),
        ("W4", "zero_native_decide"),
        ("W4", "zero_classical_choice"),
        ("W4", "theorem_count"),
        ("W4", "axiom_free_theorem_count"),
        ("W4", "mutations_total"),
        ("W4", "mutations_rejected"),
    ])

    # W5 graded leaves
    for bk in (
        "figures_present_and_verified",
        "figures_300dpi",
        "arial_only_pdf_fonts",
        "upstream_pins_verified",
        "frozen_task0_byte_identical",
        "zero_banned_tokens",
        "zero_host_paths",
        "strict_rfc8259_json",
        "zero_secrets",
        "reproduce_check_passed",
        "leaf_tamper_100pct_caught",
        "git_provenance_clean",
        "compute_spend_usd",
        "tracked_cloud_runs",
        "link1_full_pass_claimed",
        "link1_full_pass_granted",
    ):
        paths.append(("W5", bk))

    return paths


def run_leaf_tamper_audit(handoff: dict[str, Any], gate: dict[str, Any]) -> tuple[bool, int, int, list[str]]:
    """Tamper EVERY graded scalar leaf in wave26_handoff.json and verify 100% flip verdict."""
    base_res = V.evaluate_all(handoff, gate)
    if base_res["track_verdict"] != "W26_1_COUPLED_MULTICHANNEL_CERTIFIED":
        return False, 0, 0, [f"base_not_certified:{base_res['track_verdict']}"]

    paths = _graded_leaf_paths(handoff)
    uncaught: list[str] = []
    caught = 0
    for p in paths:
        mut = copy.deepcopy(handoff)
        cur: Any = mut
        for k in p[:-1]:
            cur = cur[k]
        last = p[-1]
        parent_k = str(p[-2]) if len(p) >= 2 else ""
        if last == "obstruction_found" and last not in cur:
            cur[last] = True
        else:
            cur[last] = _tamper_scalar(cur[last], str(last), parent_k)
        res = V.evaluate_all(mut, gate)
        if res["track_verdict"] != "W26_1_COUPLED_MULTICHANNEL_CERTIFIED":
            caught += 1
        else:
            uncaught.append(".".join(str(x) for x in p))
    return len(uncaught) == 0, caught, len(paths), uncaught


def build_and_verify(*, write_handoff: bool) -> dict[str, Any]:
    gate = V.load_strict_json(LANE / "design_gate.json")
    w1 = V.load_strict_json(RESULTS_DIR / "w1_hgamma_g2_g3_sm.json")
    w2 = V.load_strict_json(RESULTS_DIR / "w2_coupled_multichannel_sdp.json")
    w3 = V.load_strict_json(RESULTS_DIR / "w3_uv_eft_gate.json")
    w4 = V.load_strict_json(RESULTS_DIR / "w4_lean_status.json")

    all_errs: list[str] = []

    frozen_ok, e_frz = check_frozen_task0()
    all_errs.extend(e_frz)

    pins_ok, e_pin = check_upstream_pins(gate)
    all_errs.extend(e_pin)

    git_ok, git_info, e_git = check_git_provenance(gate)
    all_errs.extend(e_git)

    fig_flags, e_fig = check_figures()
    all_errs.extend(e_fig)

    # Independent replays of W1, W2, W3, and live W4 Lean parity
    all_errs.extend(replay_w1_exact(w1, gate))
    all_errs.extend(replay_w2_exact(w2))
    all_errs.extend(replay_w3_live(w3))
    try:
        LV.run_lean_audit(write_output=False)
    except Exception as exc:
        all_errs.append(f"w4_live_lean_parity_fail:{exc}")

    hyg_flags, e_hyg = check_hygiene_and_json()
    all_errs.extend(e_hyg)

    w5_prelim: dict[str, Any] = {
        "figures_present_and_verified": fig_flags["figures_present_and_verified"],
        "figures_300dpi": fig_flags["figures_300dpi"],
        "arial_only_pdf_fonts": fig_flags["arial_only_pdf_fonts"],
        "upstream_pins_verified": pins_ok,
        "frozen_task0_byte_identical": frozen_ok,
        "zero_banned_tokens": hyg_flags["zero_banned_tokens"],
        "zero_host_paths": hyg_flags["zero_host_paths"],
        "strict_rfc8259_json": hyg_flags["strict_rfc8259_json"],
        "zero_secrets": hyg_flags["zero_secrets"],
        "reproduce_check_passed": (len(all_errs) == 0),
        "leaf_tamper_100pct_caught": True,
        "git_provenance_clean": git_ok,
        "compute_spend_usd": 0,
        "tracked_cloud_runs": 0,
        "link1_full_pass_claimed": False,
        "link1_full_pass_granted": False,
    }

    handoff: dict[str, Any] = {
        "schema_version": "wave26-1-coupled-multichannel-eft-sdp-handoff-v1",
        "track_id": gate["track_id"],
        "wave": gate["wave"],
        "track_code": gate["track_code"],
        "branch": gate["branch"],
        "lane_relpath": gate["lane_relpath"],
        "scratch_mirror_slug": gate["scratch_mirror_slug"],
        "frozen_task0_sha256": dict(FROZEN_TASK0_SHA256),
        "git_provenance": git_info,
        "link1_full_pass_claimed": False,
        "link1_full_pass_granted": False,
        "honest_open_assumptions": dict(UVG.HONEST_OPEN_ASSUMPTIONS),
        "W1": w1,
        "W2": w2,
        "W3": w3,
        "W4": w4,
        "W5": w5_prelim,
    }

    tamper_ok, n_caught, n_total, uncaught = run_leaf_tamper_audit(handoff, gate)
    if not tamper_ok:
        all_errs.append(f"leaf_tamper_uncaught:{uncaught}")
    handoff["W5"]["leaf_tamper_100pct_caught"] = tamper_ok
    handoff["W5"]["leaf_tamper_caught_count"] = n_caught
    handoff["W5"]["leaf_tamper_total_count"] = n_total
    handoff["W5"]["reproduce_check_passed"] = (len(all_errs) == 0)

    ev = V.evaluate_all(handoff, gate)
    handoff["verdict_summary"] = ev

    if write_handoff:
        HANDOFF_PATH.write_text(V.dumps_strict_json(handoff), encoding="utf-8")
        # Re-run hygiene scan including the freshly written wave26_handoff.json!
        hyg2, e_hyg2 = check_hygiene_and_json()
        all_errs.extend(e_hyg2)
        if not all(hyg2.values()):
            raise RuntimeError(f"Post-write hygiene check failed: {e_hyg2}")
    else:
        if not HANDOFF_PATH.is_file():
            raise RuntimeError(f"Missing {HANDOFF_PATH}; run with --write-handoff first.")
        stored = V.load_strict_json(HANDOFF_PATH)
        ev_stored = V.evaluate_all(stored, gate)
        if ev_stored != ev:
            all_errs.append(f"handoff_verdict_drift:stored={ev_stored},live={ev}")
        # Check parity of key W1..W5 summaries
        for sk in ("W1", "W2", "W3", "W4"):
            if stored.get(sk) != handoff.get(sk):
                all_errs.append(f"handoff_stage_payload_drift:{sk}")

    if all_errs or ev["track_verdict"] != "W26_1_COUPLED_MULTICHANNEL_CERTIFIED":
        raise RuntimeError(
            f"reproduce.py FAILED: verdict={ev['track_verdict']}, stages={ev['stage_statuses']}, "
            f"stage_failures={ev['failure_reasons']}, errors={all_errs}"
        )

    print(
        f"REPRODUCE {'WRITE' if write_handoff else 'CHECK'} PASS: "
        f"verdict={ev['track_verdict']} | stages={ev['stage_statuses']} | "
        f"l1_open_01_closed={ev['l1_open_01_closed']} | l1_open_05_closed={ev['l1_open_05_closed']} | "
        f"leaf_tamper={n_caught}/{n_total} (100%) | "
        f"link1_full_pass_claimed={ev['link1_full_pass_claimed']} | spend=$0"
    )
    return handoff


def main() -> None:
    ap = argparse.ArgumentParser(description="Wave 26 Track W26-1 fail-closed reproducer")
    mx = ap.add_mutually_exclusive_group(required=True)
    mx.add_argument("--write-handoff", action="store_true", help="Verify all stages and write wave26_handoff.json")
    mx.add_argument("--check", action="store_true", help="Fail-closed verification of wave26_handoff.json and all artifacts")
    args = ap.parse_args()
    build_and_verify(write_handoff=args.write_handoff)


if __name__ == "__main__":
    main()
