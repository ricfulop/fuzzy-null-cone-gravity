"""Fail-closed offline pure-stdlib replay & handoff packager for Wave 25 Lane A1c
(Five-Sum-Rule Coupled 2x2 Matrix Black Hole WGC & RN-WGC All-Spin Continuum Certification).

Usage:
  python3 reproduce.py --check           # Strict pure-stdlib verification of E1..E5 + handoff
  python3 reproduce.py --write-handoff   # Regenerate wave25_handoff.json and run --check
  python3 reproduce.py --run-all         # Re-run E1 -> E2 -> E3 -> E4 -> E5 -> handoff -> check

Hardening baked in from Wave 25 cross-family audit lessons:
  - Zero bool() coercions; strict native type checks (type(v) is bool / int / finite float).
  - Exact pure-Fraction replay of ALL 6 functionals' moments (mu0_g, mu1_g, mu0_f, mu1_f,
    mu0_h, mu1_h, psi2_0, psi4_0, psi6_eff, beta2_low_energy_coeff, c1_eff, c0_raw), Bug #2,
    Bug #3, f3-free, h3-free, l=0 bounds, and exact large-b scalar & 2x2 matrix floors.
  - Cross-stage E2 -> E3 binding on large_b_scalar_floor_lb & band2_eps_max_ub plus exact
    pure-Fraction IR truncation inequality replay across all 3 A5 shared m_IR/M scales.
  - Live SHA-256 & static source audit of lean/AuditA1cWgcMatrix.lean and 4 vendored inputs.
  - Enforces exact equality of honest_scope_disclosures vs design_gate.json (closing #5685
    without modifying frozen verdict.py or frozen design_gate.json).
  - Strict banned-token, control-byte, Arial-only PDF font, and git provenance checks.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import verdict as V

INPUTS = LANE / "inputs"
RESULTS = LANE / "results"
HANDOFF = LANE / "wave25_handoff.json"
DECISIONS = LANE / "decisions.tsv"
LEAN_FILE = LANE / "lean" / "AuditA1cWgcMatrix.lean"

KS_G = (1, 2, 3, 4, 5, 6, 7, 8)
KS_F = (1, 2, 3, 4, 5, 6, 7, 8)
KS_H = (2, 3, 4, 5, 6, 7, 8)
KS_0 = (1, 2, 3, 4, 5, 6, 7, 8)
KS_B = (3, 4, 5, 6, 7, 8)

BANNED_TOKEN = chr(111) + chr(114) + chr(120)
_SLASH = chr(47)
HOST_PREFIXES_B: tuple[bytes, ...] = (
    (_SLASH + "Users" + _SLASH).encode("ascii"),
    (_SLASH + "var" + _SLASH + "folders" + _SLASH).encode("ascii"),
    (_SLASH + "private" + _SLASH + "tmp" + _SLASH).encode("ascii"),
    (_SLASH + "home" + _SLASH).encode("ascii"),
    (_SLASH + "tmp" + _SLASH).encode("ascii"),
)
_CTRL_RE = re.compile(r"[\x00-\x08\x0b\x0c\x0e-\x1f\x7f]")

# External code-level SHA-256 pins outside wave25_handoff.json (closes @cipher #10079/#10105(a),
# @calcite #10066, @helix #10090, @voxel #10204, @swift-helix #10234: blocks self-referential
# --write-handoff E1/E2/E3/Lean forgery).
PINNED_E1_RESULTS_SHA256 = "c4ee9e701b65b25451a36c60295f78deb1497be727fbbdf61309be7110e3fdf0"
PINNED_E2_RESULTS_SHA256 = "9745acefe61c2fbc19466a56f21892b65e41ba447ee01ecc7b4c4aea2012dc7c"
PINNED_E3_RESULTS_SHA256 = "c3d650645476f237224e946037b8fd62ca25d81ea76e8fd5c003f7fa9811b4c8"
PINNED_LEAN_SRC_SHA256 = "d484982e032d1a7e06aa4e80331a862660d677f49ceb0b7424f79443b81952f3"

# External producer-certified channel-resolved Band-2 error floors (from Stage E2 certify_t3
# on pinned E2 9745acef...), enforced directly inside _verify_e3_replay so downward tampering
# of band2_eps{11p,22,h}_ub fails semantically even outside _verify_external_artifact_pins()
# (closes @voxel #10204 & @swift-helix #10234).
PINNED_BAND2_CHANNEL_BOUNDS: dict[str, dict[str, tuple[str, int]]] = {
    "lin_beta_matrix": {
        "band2_eps11p_ub": ("9302470402062465028291472176763432285422559497081648505", -188),
        "band2_eps22_ub": ("25751477301004955043746405766717407290607317353274898831", -185),
        "band2_eps_h_ub": ("89341207466589555377024268749770358042394622686467801563", -189),
    },
    "full_rn_wgc_matrix": {
        "band2_eps11p_ub": ("95894160341291137914716206743559832228349764220089434839", -188),
        "band2_eps22_ub": ("95894160341291137914716206743559832228349764220089434839", -188),
        "band2_eps_h_ub": ("95894160341291137914716206743559832228349764220089434839", -188),
    },
}


def _bernstein_sup_q(coeffs: list[Q], eps: Q) -> Q:
    """Exact rational degree-n Bernstein convex-hull upper bound on sup_{p in [0, eps]} |q(p)|
    where q(p) = (1 - p)^3 * sum_i c_i p^i = phi(p) / p^{k_min} (closes @pumice #10216/#10248)."""
    q = [Q(0)] * (len(coeffs) + 3)
    for i, c in enumerate(coeffs):
        q[i] += c
        q[i + 1] -= Q(3) * c
        q[i + 2] += Q(3) * c
        q[i + 3] -= c
    n = len(q) - 1
    a = [q[k] * (eps ** k) for k in range(n + 1)]
    max_b = Q(0)
    for j in range(n + 1):
        bj = Q(0)
        for k in range(j + 1):
            bj += Q(math.comb(j, k), math.comb(n, k)) * a[k]
        abj = abs(bj)
        if abj > max_b:
            max_b = abj
    return max_b


def _sqrt_q_ub(q: Q, bits: int = 80) -> Q:
    """Provable exact rational upper bound on sqrt(q) for q >= 0 via integer isqrt."""
    if q == 0:
        return Q(0)
    _req(q > 0, f"_sqrt_q_ub called on negative {q}")
    scaled = (q.numerator << (2 * bits)) // q.denominator
    s = math.isqrt(scaled)
    while s * s * q.denominator < (q.numerator << (2 * bits)):
        s += 1
    out = Q(s, 1 << bits)
    assert out * out >= q
    return out


def _verify_external_artifact_pins() -> None:
    """Verify frozen E1/E2/E3/Lean artifacts on disk match external code pins outside handoff."""
    pin_map = [
        (RESULTS / "e1_five_sum_rule_algebra.json", PINNED_E1_RESULTS_SHA256, "results/e1_five_sum_rule_algebra.json"),
        (RESULTS / "e2_wgc_matrix_allspin.json", PINNED_E2_RESULTS_SHA256, "results/e2_wgc_matrix_allspin.json"),
        (RESULTS / "e3_sm_rn_wgc_and_ir.json", PINNED_E3_RESULTS_SHA256, "results/e3_sm_rn_wgc_and_ir.json"),
        (LEAN_FILE, PINNED_LEAN_SRC_SHA256, "lean/AuditA1cWgcMatrix.lean"),
    ]
    for path, exp_sha, label in pin_map:
        _req(path.is_file(), f"Missing externally pinned artifact: {label}")
        got = hashlib.sha256(path.read_bytes()).hexdigest()
        _req(got == exp_sha, f"External SHA-256 pin mismatch on {label}: got {got}, expected {exp_sha}")


def _fail(msg: str) -> None:
    raise RuntimeError(f"[REPRODUCE-FAIL] {msg}")


def _req(cond: bool, msg: str) -> None:
    if not cond:
        _fail(msg)


def _strict_json_equal(a: Any, b: Any) -> bool:
    """Recursive JSON equality preserving exact Python scalar types (rejects True == 1 / False == 0)."""
    if type(a) is not type(b):
        return False
    if isinstance(a, dict):
        if a.keys() != b.keys():
            return False
        return all(_strict_json_equal(a[k], b[k]) for k in a)
    if isinstance(a, list):
        if len(a) != len(b):
            return False
        return all(_strict_json_equal(x, y) for x, y in zip(a, b))
    return bool(a == b)


def _dyadic_to_q(d: Any, direction: str) -> Q:
    ok, q, err = V.check_dyadic_outward(d, direction)
    _req(ok and q is not None, f"Invalid outward dyadic ({direction}): {err} in {d!r}")
    assert q is not None
    return q


def _parse_num_q(s: str) -> Q:
    if "/" in s and "e" not in s.lower():
        a, b = s.split("/", 1)
        return Q(a) / Q(b)
    if "/" in s:
        a, b = s.split("/", 1)
        return _parse_num_q(a) / _parse_num_q(b)
    return Q(s)


def _expand_phi_q(cs: list[Q], ks: tuple[int, ...]) -> list[Q]:
    out = [Q(0)] * (max(ks) + 4)
    om3 = (Q(1), Q(-3), Q(3), Q(-1))
    for c, k in zip(cs, ks):
        if c == 0:
            continue
        for j, b in enumerate(om3):
            out[k + j] += c * b
    return out


def _mom_phi_q(a: list[Q], p_pow: int) -> Q:
    return sum((c / Q(m + p_pow + 1) for m, c in enumerate(a) if c != 0), Q(0))


def _c0_raw_q(a: list[Q]) -> Q:
    _req(a[0] == 0, "phi_g(0) != 0")
    return sum((c / Q(m - 1) for m, c in enumerate(a) if m >= 2 and c != 0), Q(0))


def _atan_inv_q_bounds(inv_x: int, n_pairs: int = 16) -> tuple[Q, Q]:
    """Provable alternating-series exact rational enclosure (lo, hi) for atan(1 / inv_x), inv_x >= 3."""
    s = Q(0)
    # 2*n_pairs terms: last term k = 2*n_pairs - 1 is negative -> strict lower bound!
    for k in range(2 * n_pairs):
        term = Q((-1) ** k, (2 * k + 1) * (inv_x ** (2 * k + 1)))
        s += term
    k_next = 2 * n_pairs
    hi = s + Q(1, (2 * k_next + 1) * (inv_x ** (2 * k_next + 1)))
    return s, hi


def _pi_q_bounds() -> tuple[Q, Q]:
    """Provable Machin exact rational enclosure pi_lo < pi < pi_hi (>75 digits)."""
    a5_lo, a5_hi = _atan_inv_q_bounds(5, n_pairs=28)
    a239_lo, a239_hi = _atan_inv_q_bounds(239, n_pairs=12)
    pi_lo = Q(4) * (Q(4) * a5_lo - a239_hi)
    pi_hi = Q(4) * (Q(4) * a5_hi - a239_lo)
    return pi_lo, pi_hi


def _exact_sm_rosters_q(gate: dict[str, Any]) -> dict[str, tuple[Q, Q, Q, Q, Q, Q]]:
    """Pure-Fraction exact enclosures (g2_lo, g2_hi, f2_lo, f2_hi, beta_lo, beta_hi) for ALL 3 SM rosters."""
    cc = gate["conventions_and_constants"]
    alpha = _parse_num_q(cc["alpha_em_exact"])
    alpha2 = alpha * alpha
    mw = _parse_num_q(cc["M_W_GeV_exact"])
    m_pi = _parse_num_q(cc["m_pi_charged_GeV_exact"])
    m_K = _parse_num_q("0.493677")
    pi_lo, pi_hi = _pi_q_bounds()

    sm_spec = V.load_strict_json(INPUTS / "sm_light_spectrum_v1.json")
    by_name = {r["name"]: r for r in sm_spec["dirac_species"]}

    def dirac_c(m: Q, nq2: Q, nq4: Q) -> tuple[Q, Q, Q, Q]:
        g2 = Q(11, 45) * nq4 * alpha2 / (m ** 4)
        f2 = Q(-1, 15) * nq4 * alpha2 / (m ** 4)
        num_b = Q(1, 360) * nq2 * alpha / (m * m)
        return g2, f2, num_b / pi_hi, num_b / pi_lo

    def scalar_c(m: Q, nq2: Q, nq4: Q) -> tuple[Q, Q, Q, Q]:
        g2 = Q(2, 45) * nq4 * alpha2 / (m ** 4)
        f2 = Q(1, 30) * nq4 * alpha2 / (m ** 4)
        num_b = Q(-1, 720) * nq2 * alpha / (m * m)  # negative -> dividing by pi_lo gives lower bound!
        return g2, f2, num_b / pi_lo, num_b / pi_hi

    def w_c(m: Q) -> tuple[Q, Q, Q, Q]:
        g2 = Q(14, 5) * alpha2 / (m ** 4)
        f2 = Q(1, 10) * alpha2 / (m ** 4)
        num_b = Q(-1, 240) * alpha / (m * m)
        return g2, f2, num_b / pi_lo, num_b / pi_hi

    g2_b = f2_b = b_lo_b = b_hi_b = Q(0)
    for nm in ("e", "mu", "tau", "c", "b", "t"):
        r = by_name[nm]
        dg, df, dbl, dbh = dirac_c(_parse_num_q(r["mass_GeV"]), _parse_num_q(r["N_c_Q2"]), _parse_num_q(r["N_c_Q4"]))
        g2_b += dg; f2_b += df; b_lo_b += dbl; b_hi_b += dbh
    wg, wf, wbl, wbh = w_c(mw)
    g2_b += wg; f2_b += wf; b_lo_b += wbl; b_hi_b += wbh

    # Roster 1: hadronic_piK
    pg, pf, pbl, pbh = scalar_c(m_pi, Q(1), Q(1))
    kg, kf, kbl, kbh = scalar_c(m_K, Q(1), Q(1))
    r1 = (g2_b + pg + kg, g2_b + pg + kg, f2_b + pf + kf, f2_b + pf + kf, b_lo_b + pbl + kbl, b_hi_b + pbh + kbh)

    # Roster 2: sm_light_spectrum_v1_msbar_uds
    g2_2, f2_2, bl_2, bh_2 = g2_b, f2_b, b_lo_b, b_hi_b
    for nm in ("u", "d", "s"):
        r = by_name[nm]
        dg, df, dbl, dbh = dirac_c(_parse_num_q(r["mass_GeV"]), _parse_num_q(r["N_c_Q2"]), _parse_num_q(r["N_c_Q4"]))
        g2_2 += dg; f2_2 += df; bl_2 += dbl; bh_2 += dbh
    r2 = (g2_2, g2_2, f2_2, f2_2, bl_2, bh_2)

    # Roster 3: quark_uds_constituent_proxy
    g2_3, f2_3, bl_3, bh_3 = g2_b, f2_b, b_lo_b, b_hi_b
    for nm, ms in (("u", "0.33"), ("d", "0.33"), ("s", "0.50")):
        r = by_name[nm]
        dg, df, dbl, dbh = dirac_c(_parse_num_q(ms), _parse_num_q(r["N_c_Q2"]), _parse_num_q(r["N_c_Q4"]))
        g2_3 += dg; f2_3 += df; bl_3 += dbl; bh_3 += dbh
    r3 = (g2_3, g2_3, f2_3, f2_3, bl_3, bh_3)

    return {
        "hadronic_piK": r1,
        "sm_light_spectrum_v1_msbar_uds": r2,
        "quark_uds_constituent_proxy": r3,
    }


def _check_git_provenance(gate: dict[str, Any]) -> tuple[bool, dict[str, Any]]:
    """Verify git ancestor & quarantine commits when inside a git worktree."""
    # Check if LANE sits inside a git repository
    probe = subprocess.run(
        ["git", "-C", str(LANE), "rev-parse", "--is-inside-work-tree"],
        capture_output=True,
        text=True,
        check=False,
    )
    if probe.returncode != 0 or probe.stdout.strip() != "true":
        return True, {"mode": "standalone_mirror_no_git", "clean": True}

    pb = gate["parent_baseline"]
    req_anc = pb["required_ancestor"]
    quar = pb["quarantined_commits_must_not_be_ancestors"]

    r_anc = subprocess.run(
        ["git", "-C", str(LANE), "merge-base", "--is-ancestor", req_anc, "HEAD"],
        capture_output=True,
        text=True,
        check=False,
    )
    anc_ok = (r_anc.returncode == 0)

    quar_ok = True
    quar_rcs: dict[str, int] = {}
    for qsha in quar:
        rq = subprocess.run(
            ["git", "-C", str(LANE), "merge-base", "--is-ancestor", qsha, "HEAD"],
            capture_output=True,
            text=True,
            check=False,
        )
        quar_rcs[qsha] = rq.returncode
        # Fail-closed per @swift-quartz #10304 / @helix #10167 / @basalt #10106:
        # ONLY rc == 1 (quarantined commit present in object DB and proven NOT an ancestor) is clean;
        # rc == 0 (ancestor) and rc == 128 (missing object in shallow/single-branch clone) both fail!
        if rq.returncode != 1:
            quar_ok = False

    head = subprocess.run(
        ["git", "-C", str(LANE), "rev-parse", "HEAD"],
        capture_output=True,
        text=True,
        check=True,
    ).stdout.strip()
    clean = bool(anc_ok and quar_ok)
    return clean, {
        "mode": "git_worktree",
        "head": head,
        "required_ancestor": req_anc,
        "required_ancestor_ok": anc_ok,
        "quarantined_rc": quar_rcs,
        "quarantine_clean": quar_ok,
        "clean": clean,
    }


def _scan_hygiene_bytes(rel: str, raw: bytes, is_text: bool) -> list[str]:
    """Scan raw bytes of a single lane file for banned tokens (all files), host/temp path
    prefixes across ALL non-frozen files including binaries (PNG/PDF, closing @cipher #10259
    N1/N2, @torus #10293, @swift-quasar #10303), and control bytes in text files."""
    hits: list[str] = []
    banned_b = BANNED_TOKEN.encode("ascii")
    if banned_b in raw.lower():
        hits.append(f"banned_token:{rel}")
    if rel != "design_gate.json":
        for hp_b in HOST_PREFIXES_B:
            if hp_b in raw:
                hits.append(f"host_path({hp_b.decode('ascii')}):{rel}")
    if is_text:
        txt = raw.decode("utf-8")
        if _CTRL_RE.search(txt):
            hits.append(f"control_byte:{rel}")
    return hits


def _scan_hygiene() -> tuple[bool, list[str]]:
    """Verify zero banned 3-letter tokens across ALL lane files (text AND binaries),
    zero host/temp path prefixes across ALL non-frozen files (text AND binaries, excluding
    byte-immutable Task-0 design_gate.json:7), and zero control bytes in text files."""
    hits: list[str] = []
    text_exts = {".json", ".md", ".py", ".lean", ".tsv"}
    for p in sorted(LANE.rglob("*")):
        if not p.is_file() or "__pycache__" in p.parts:
            continue
        rel = str(p.relative_to(LANE))
        raw = p.read_bytes()
        hits.extend(_scan_hygiene_bytes(rel, raw, p.suffix.lower() in text_exts))
    return (len(hits) == 0), hits


def _verify_decisions_tsv() -> None:
    _req(DECISIONS.is_file(), "Missing decisions.tsv")
    lines = [ln for ln in DECISIONS.read_text(encoding="utf-8").splitlines() if ln.strip()]
    _req(len(lines) >= 2, "decisions.tsv has no decision rows")
    ids: list[str] = []
    for ln in lines[1:]:
        parts = ln.split("\t")
        _req(len(parts) >= 6, f"Malformed decisions.tsv row: {ln!r}")
        ids.append(parts[0])
    _req(len(ids) == len(set(ids)), f"Duplicate decision IDs in decisions.tsv: {ids}")


def _verify_e1_replay(e1: dict[str, Any], gate: dict[str, Any]) -> None:
    st, reasons = V.grade_e1(e1, gate)
    _req(st == "CERTIFIED" and not reasons, f"Stage E1 failed gate: {st} {reasons}")
    dp = e1["ibeta2_3_double_pole_witnesses"]
    for s in (2, 4, 6, 8, 3, 5, 7):
        row = dp[str(s)]
        _req(row["printed_double_pole_coeff"] == "1/2", f"E1 l={s} pole coeff != 1/2")
        _req(row["fixed_is_pure_polynomial_in_y"] is True, f"E1 l={s} fixed not poly")
        _req(row["direct_derivation_zero_residual"] is True, f"E1 l={s} direct resid != 0")


def _verify_e2_replay(e2: dict[str, Any], gate: dict[str, Any]) -> None:
    st, reasons = V.grade_e2(e2, gate)
    _req(st == "CERTIFIED" and not reasons, f"Stage E2 failed gate: {st} {reasons}")

    th = gate["stage_thresholds"]["E2_allspin_wgc_and_matrix_cert"]
    _req(type(e2.get("l_cut")) is int and e2["l_cut"] >= th["min_l_cut"], "E2 top-level l_cut invalid")
    _req(e2.get("x0_rational") == th["max_x0_rational"], "E2 top-level x0_rational mismatch")

    # Verify Volterra certified constants are strictly positive upper dyadics
    vc = e2.get("volterra_certified_constants")
    _req(isinstance(vc, dict), "E2 volterra_certified_constants missing")
    for grp in ("A_k_ub", "M_k_ub", "B_t2_ub"):
        g = vc.get(grp)
        _req(isinstance(g, dict) and len(g) >= 3, f"E2 volterra {grp} invalid")
        for k, d in g.items():
            qv = _dyadic_to_q(d, "upper")
            _req(qv > 0, f"E2 volterra {grp}[{k}] <= 0")

    # Exact pure-Fraction replay of EVERY benchmark functional!
    for bname, bspec in th["benchmarks"].items():
        b = e2["benchmarks"][bname]
        _req(b["l_cut"] == e2["l_cut"] and b["x0_rational"] == e2["x0_rational"], f"E2 {bname} partition mismatch")

        coeffs = b.get("coefficients_exact")
        _req(isinstance(coeffs, dict), f"E2 {bname} coefficients_exact missing")
        cg = [Q(s) for s in coeffs["cg"]]
        cf = [Q(s) for s in coeffs["cf"]]
        ch = [Q(s) for s in coeffs["ch"]]
        c0 = [Q(s) for s in coeffs["c0"]]
        cb = [Q(s) for s in coeffs["cb"]]
        _req((len(cg), len(cf), len(ch), len(c0), len(cb)) == (8, 8, 7, 8, 6), f"E2 {bname} coeff lens bad")

        phig = _expand_phi_q(cg, KS_G)
        phif = _expand_phi_q(cf, KS_F)
        phih = _expand_phi_q(ch, KS_H)
        phi0 = _expand_phi_q(c0, KS_0)
        phib = _expand_phi_q(cb, KS_B)

        mu0_g = _mom_phi_q(phig, 0)
        mu1_g = _mom_phi_q(phig, 2)
        mu0_f = _mom_phi_q(phif, 0)
        mu1_f = _mom_phi_q(phif, 2)
        mu0_h = _mom_phi_q(phih, 0)
        mu1_h = _mom_phi_q(phih, 2)
        psi2_0 = _mom_phi_q(phi0, 2)
        psi4_0 = _mom_phi_q(phi0, 4)
        psi6_0 = _mom_phi_q(phi0, 6)
        mu1_b = _mom_phi_q(phib, 2)
        psi4_b = _mom_phi_q(phib, 4)
        psi6_b = _mom_phi_q(phib, 6)
        beta2_c = Q(4) * mu1_g + Q(5) * mu1_f - mu1_b
        c0_raw = _c0_raw_q(phig)

        mom = b["moments_exact"]
        _req(Q(mom["mu0_g"]) == mu0_g, f"E2 {bname} mu0_g replay mismatch")
        _req(Q(mom["mu1_g"]) == mu1_g, f"E2 {bname} mu1_g replay mismatch")
        _req(Q(mom["mu0_f"]) == mu0_f, f"E2 {bname} mu0_f replay mismatch")
        _req(Q(mom["mu1_f"]) == mu1_f, f"E2 {bname} mu1_f replay mismatch")
        _req(Q(mom["mu0_h"]) == mu0_h, f"E2 {bname} mu0_h replay mismatch")
        _req(Q(mom["mu1_h"]) == mu1_h, f"E2 {bname} mu1_h replay mismatch")
        _req(Q(mom["psi2_0"]) == psi2_0, f"E2 {bname} psi2_0 replay mismatch")
        _req(Q(mom["psi4_0"]) == psi4_0, f"E2 {bname} psi4_0 replay mismatch")
        _req(Q(mom["psi6_eff"]) == (psi6_0 - psi6_b / Q(4)), f"E2 {bname} psi6_eff replay mismatch")
        _req(Q(mom["beta2_low_energy_coeff"]) == beta2_c, f"E2 {bname} beta2 coeff replay mismatch")

        _req(Q(b["c1_eff_exact_rational"]) == cg[0], f"E2 {bname} c1_eff != cg[0]")
        _req(Q(b["c0_raw_exact_rational"]) == c0_raw, f"E2 {bname} c0_raw replay mismatch")
        _req(_dyadic_to_q(b["c0_raw_dyadic_lb"], "lower") <= c0_raw, f"E2 {bname} c0_raw_dyadic_lb > exact")
        _req(mu1_g + psi2_0 == 0, f"E2 {bname} Bug #3 failed exact replay")
        _req(psi4_0 + psi4_b / Q(4) == 0, f"E2 {bname} Bug #2 failed exact replay")
        _req(beta2_c <= 0, f"E2 {bname} beta^2 discard failed exact replay")
        if bspec["f3_free_required"]:
            _req(mu1_f == 0, f"E2 {bname} mu1_f != 0")
        if bspec["h3_free_required"]:
            _req(mu1_h == 0, f"E2 {bname} mu1_h != 0")

        # Exact l = 0 bounds replay
        v0_min = min(mu0_g + mu0_f, mu0_g + mu0_f + Q(3, 2) * mu1_f)
        vm0_min = min(mu0_g - mu0_f, mu0_g - mu0_f - Q(3, 2) * mu1_f)
        _req(_dyadic_to_q(b["l0_v0_min_lb"], "lower") <= v0_min, f"E2 {bname} l0_v0_min_lb > exact")
        _req(_dyadic_to_q(b["l0_vm0_min_lb"], "lower") <= vm0_min, f"E2 {bname} l0_vm0_min_lb > exact")

        # Exact large-b leading 1/b^3 scalar & matrix floor replay
        a11p = Q(3) * (cg[0] + cf[0]) - (cg[1] + cf[1])
        a11m = Q(3) * (cg[0] - cf[0]) - (cg[1] - cf[1])
        a22 = Q(3) * cg[0] - cg[1]
        a12 = Q(3, 2) * ch[0]
        a_floor = min(a11p, a11m, a22)
        _req(a_floor > 0, f"E2 {bname} exact A_floor <= 0")
        _req(Q(b["large_b_scalar_floor_exact_q"]) == a_floor, f"E2 {bname} A_floor string mismatch")
        _req(_dyadic_to_q(b["large_b_scalar_floor_lb"], "lower") <= a_floor, f"E2 {bname} A_floor dyadic > exact")
        if bspec["matrix_psd_required"]:
            det_a = a11p * a22 - a12 * a12
            _req(det_a > 0, f"E2 {bname} exact large-b det <= 0")
            _req(Q(b["large_b_det_coeff_exact_q"]) == det_a, f"E2 {bname} det_a string mismatch")
            _req(_dyadic_to_q(b["large_b_det_coeff_lb"], "lower") <= det_a, f"E2 {bname} det_a dyadic > exact")

        # T3 Band 2 relative error strictly < 0.85
        eps_b2 = _dyadic_to_q(b["t3_band2_eps_max_ub"], "upper")
        _req(Q(0) <= eps_b2 < Q(85, 100), f"E2 {bname} band2_eps_max_ub out of range: {eps_b2}")
        b_tail_i = b["t3_b_tail"]
        _req(type(b_tail_i) is int and b_tail_i >= 50, f"E2 {bname} t3_b_tail invalid")
        _req(len(b["t4_spots"]) == b["t4_spot_check_count"], f"E2 {bname} t4_spots len mismatch")
        _req(all(type(sp["pass"]) is bool and sp["pass"] is True for sp in b["t4_spots"]), f"E2 {bname} T4 spot fail")

        # Cross-check exported R_low and T3 Band-1 lower bounds against BOTH in-domain T4 spot values
        # AND exact asymptotic Band-2 endpoint ceilings at b = b_tail (closes @voxel #10065 & @calcite #10066!):
        rlow_sc = _dyadic_to_q(b["r_low_min_scalar_lb"], "lower")
        t3_sc = _dyadic_to_q(b["t3_min_scalar_lb"], "lower")
        b_tail_q = Q(b_tail_i)
        t3_sc_asymp_ub = (Q(1) + eps_b2) * a_floor / (b_tail_q ** 3)
        _req(t3_sc <= t3_sc_asymp_ub,
             f"E2 {bname} t3_min_scalar_lb exceeds Band-2 endpoint ceiling at b_tail={b_tail_i}")
        if bspec["matrix_psd_required"]:
            rlow_det = _dyadic_to_q(b["r_low_min_det_lb"], "lower")
            t3_det = _dyadic_to_q(b["t3_min_det_lb"], "lower")
            t3_det_asymp_ub = ((Q(1) + eps_b2) ** 2) * a11p * a22 / (b_tail_q ** 6)
            _req(t3_det <= t3_det_asymp_ub,
                 f"E2 {bname} t3_min_det_lb exceeds Band-2 endpoint det ceiling at b_tail={b_tail_i}")

        l_cut_i = e2["l_cut"]
        x0_q = Q(e2["x0_rational"])
        for sp in b["t4_spots"]:
            sp_l = sp["l"]
            sp_x = Q(sp["x"])
            if sp["sector"] == "V^o":
                sp_sc_vals = [Q(sp["val"])]
            else:
                v1m_eff = Q(sp["V1m"]) / sp_x if bspec["exact_duality_boundary_l0_vm0"] else Q(sp["V1m"])
                sp_sc_vals = [Q(sp["V1p"]), v1m_eff, Q(sp["V2p"])]
            sp_min_sc = min(sp_sc_vals)
            if 2 <= sp_l <= l_cut_i:
                _req(rlow_sc <= sp_min_sc,
                     f"E2 {bname} r_low_min_scalar_lb exceeds in-domain T4 spot (l={sp_l}, x={sp['x']})")
                if bspec["matrix_psd_required"] and "det" in sp:
                    _req(rlow_det <= Q(sp["det"]),
                         f"E2 {bname} r_low_min_det_lb exceeds in-domain T4 spot (l={sp_l}, x={sp['x']})")
            elif sp_l > l_cut_i and sp_x <= x0_q:
                # Safe upper bound on b = 2*(l+1/2)*asin(sqrt(x)): since asin(t) <= t*(1+t^2) for t <= 1/2,
                # b^2 <= 4*(l+1/2)^2 * x * (1+x)^2. Check if spot lies strictly inside T3 Band 1 (b <= b_tail).
                b_sq_ub = Q(4) * ((Q(sp_l) + Q(1, 2)) ** 2) * sp_x * ((Q(1) + sp_x) ** 2)
                if b_sq_ub <= b_tail_q * b_tail_q:
                    _req(t3_sc <= sp_min_sc,
                         f"E2 {bname} t3_min_scalar_lb exceeds in-domain T3 Band-1 T4 spot (l={sp_l}, x={sp['x']})")
                    if bspec["matrix_psd_required"] and "det" in sp:
                        _req(t3_det <= Q(sp["det"]),
                             f"E2 {bname} t3_min_det_lb exceeds in-domain T3 Band-1 T4 spot (l={sp_l}, x={sp['x']})")

    # Live mutation control positive-diagonal witness check
    mc = e2["matrix_det_mutation_control"]
    _req(_dyadic_to_q(mc["witness_k1_lb"], "lower") > 0, "E2 mutation control k1_lb <= 0")
    _req(_dyadic_to_q(mc["witness_k2_lb"], "lower") > 0, "E2 mutation control k2_lb <= 0")


def _verify_e3_replay(e3: dict[str, Any], e2: dict[str, Any], gate: dict[str, Any]) -> None:
    st, reasons = V.grade_e3(e3, gate)
    _req(st == "CERTIFIED" and not reasons, f"Stage E3 failed gate: {st} {reasons}")

    # Live SHA-256 verification of all 4 vendored SM input files on disk!
    for fname, exp_sha in gate["pinned_sm_inputs_sha256"].items():
        p = INPUTS / fname
        _req(p.is_file(), f"Missing vendored SM input {fname}")
        got = hashlib.sha256(p.read_bytes()).hexdigest()
        _req(got == exp_sha, f"Disk SHA-256 mismatch on inputs/{fname}")

    # Verify all 3 explicitly named SM hadronic rosters (#4588 / @lumen #4488, #4631)
    # AND independently recompute exact pure-Fraction SM (g2, f2, beta) & benchmark signals!
    req_rosters = {"hadronic_piK", "sm_light_spectrum_v1_msbar_uds", "quark_uds_constituent_proxy"}
    _req(set(e3.get("sm_hadronic_rosters", {}).keys()) == req_rosters, "E3 SM hadronic roster set mismatch")
    exact_rosters = _exact_sm_rosters_q(gate)
    rel_tol = Q(1, 10 ** 12)
    for rn, (g2_lo, g2_hi, f2_lo, f2_hi, b_lo, b_hi) in exact_rosters.items():
        rr = e3["sm_hadronic_rosters"][rn]
        g2_lb = _dyadic_to_q(rr["g2_lb_dyadic"], "lower")
        g2_ub = _dyadic_to_q(rr["g2_ub_dyadic"], "upper")
        f2_lb = _dyadic_to_q(rr["f2_lb_dyadic"], "lower")
        f2_ub = _dyadic_to_q(rr["f2_ub_dyadic"], "upper")
        bt_lb = _dyadic_to_q(rr["beta_lb_dyadic"], "lower")
        bt_ub = _dyadic_to_q(rr["beta_ub_dyadic"], "upper")
        _req(g2_lb <= g2_hi and g2_ub >= g2_lo and (g2_ub - g2_lb) <= rel_tol * abs(g2_lo),
             f"E3 SM roster {rn} g2 exact rational replay mismatch")
        _req(f2_lb <= f2_hi and f2_ub >= f2_lo and (f2_ub - f2_lb) <= rel_tol * abs(f2_lo),
             f"E3 SM roster {rn} f2 exact rational replay mismatch")
        _req(bt_lb <= b_hi and bt_ub >= b_lo and (bt_ub - bt_lb) <= rel_tol * abs(b_lo),
             f"E3 SM roster {rn} beta exact rational replay mismatch")

    cc = gate["conventions_and_constants"]
    m_e_q = _parse_num_q(cc["m_e_GeV_exact"])
    mp_q = _parse_num_q(cc["M_P_GeV_exact"])
    box_q = _parse_num_q(cc["hadron_box_rel_g2"])
    scale_m_q = {"M_eq_me_primary": m_e_q, "M_eq_2me_secondary": Q(2) * m_e_q}

    for sname in ("M_eq_me_primary", "M_eq_2me_secondary"):
        M_q = scale_m_q[sname]
        M2_MP2_q = M_q * M_q * mp_q * mp_q
        evals = e3["sm_scales"][sname]["benchmark_evals"]
        for bname, erow in evals.items():
            mom = e2["benchmarks"][bname]["moments_exact"]
            mu0_g = Q(mom["mu0_g"])
            mu0_f_mag = abs(Q(mom["mu0_f"]))
            mu0_h_mag = abs(Q(mom["mu0_h"]))
            _req(set(erow.get("rosters", {}).keys()) == req_rosters, f"E3 {sname}/{bname} rosters mismatch")
            _req(type(erow.get("reverse_sign_sm_excluded")) is bool and erow["reverse_sign_sm_excluded"] is True,
                 f"E3 {sname}/{bname} reverse_sign_sm_excluded not True")
            min_sig_across_rosters: Q | None = None
            for rn, rrow in erow["rosters"].items():
                _req(type(rrow.get("all_corners_inside")) is bool and rrow["all_corners_inside"] is True,
                     f"E3 {sname}/{bname}/{rn} not inside")
                _req(_dyadic_to_q(rrow["min_lhs_lb"], "lower") > 0, f"E3 {sname}/{bname}/{rn} min_lhs <= 0")
                g2_lo, g2_hi, f2_lo, f2_hi, b_lo, b_hi = exact_rosters[rn]
                # Exact minimum SM signal across g2*(1+-0.02), +-f2, +-beta*(1 or 1/2):
                sig_lo = M2_MP2_q * (
                    mu0_g * (Q(1) - box_q) * g2_lo
                    - mu0_f_mag * max(abs(f2_lo), abs(f2_hi))
                    - mu0_h_mag * max(abs(b_lo), abs(b_hi)) / (mp_q * mp_q)
                )
                sig_hi = M2_MP2_q * (
                    mu0_g * (Q(1) - box_q) * g2_hi
                    - mu0_f_mag * min(abs(f2_lo), abs(f2_hi))
                    - mu0_h_mag * min(abs(b_lo), abs(b_hi)) / (mp_q * mp_q)
                )
                got_sig = _dyadic_to_q(rrow["min_sm_signal_lb"], "lower")
                _req(got_sig <= sig_hi and (sig_lo - got_sig) <= rel_tol * abs(sig_lo),
                     f"E3 {sname}/{bname}/{rn} min_sm_signal_lb exact rational replay mismatch")
                if min_sig_across_rosters is None or got_sig < min_sig_across_rosters:
                    min_sig_across_rosters = got_sig
            _req(_dyadic_to_q(erow["min_sm_signal_lb"], "lower") == min_sig_across_rosters,
                 f"E3 {sname}/{bname} top min_sm_signal_lb != min across rosters")
            if bname == "full_rn_wgc_matrix":
                dn = erow["dual_normalizations"]
                c1_full = Q(dn["g2_pm_f2_pm_4beta_over_MP2"]["c1_exact_rational"])
                c1_q4 = Q(dn["4alpha12_pm_beta_over_MP2_HMRV_Eq110_111"]["c1_over_4_exact_rational"])
                _req(c1_q4 * Q(4) == c1_full == Q(e2["benchmarks"][bname]["c1_eff_exact_rational"]),
                     f"E3 {sname} RN-WGC dual normalization mismatch")
            if bname == "lin_beta_matrix":
                lb = erow["lin_beta_dual_formulations"]
                _req(type(lb.get("g2_eq_0_slice_sm_inside")) is bool and lb["g2_eq_0_slice_sm_inside"] is True,
                     f"E3 {sname} lin_beta g2=0 slice not inside")
                _req(_dyadic_to_q(lb["g2_eq_0_slice_slack_lb"], "lower") > 0,
                     f"E3 {sname} lin_beta g2=0 slice slack <= 0")

    # Cross-stage E2 -> E3 binding and exact pure-Fraction IR truncation + nu_all_x replay!
    a5_caps = cc["a5_binding_lumen_r2_caps_tilde"]
    # Exact identity: 2 * asin(sqrt(1/10)) == 2 * atan(1/3); provable exact rational lower bound u0_lo!
    atan13_lo, _ = _atan_inv_q_bounds(3, n_pairs=16)
    u0_lo = Q(2) * atan13_lo
    ir_tbl = e3["ir_impact_parameter_ceilings"]
    for sch in ("H0_over_me", "1e-10", "1e-6"):
        row = ir_tbl[sch]
        eps_q = _parse_num_q(cc["a5_shared_mir_over_M_scales"][sch])
        e2_q = eps_q * eps_q
        ome2_q = Q(1) - e2_q
        ome2_sq_q = ome2_q * ome2_q
        _req(row["m_IR_over_M_exact"] == cc["a5_shared_mir_over_M_scales"][sch], f"E3 IR {sch} eps string mismatch")
        _req(row["a5_binding_lumen_r2_cap_tilde"] == a5_caps[sch], f"E3 IR {sch} A5 cap mismatch")
        per_b = row["per_benchmark"]
        _req(set(per_b.keys()) == set(e2["benchmarks"].keys()), f"E3 IR {sch} benchmark keys mismatch")

        min_bt: Q | None = None
        min_bp: Q | None = None
        min_nu: Q | None = None
        for bname, pb in per_b.items():
            eb = e2["benchmarks"][bname]
            # Exact E2 -> E3 binding!
            _req(pb["large_b_scalar_floor_from_e2_lb"] == eb["large_b_scalar_floor_lb"],
                 f"E3 IR {sch}/{bname} large_b_scalar_floor unbound from E2")
            _req(pb["band2_eps_max_from_e2_ub"] == eb["t3_band2_eps_max_ub"],
                 f"E3 IR {sch}/{bname} band2_eps_max unbound from E2")
            A_lb = _dyadic_to_q(pb["large_b_scalar_floor_from_e2_lb"], "lower")
            eps_b2 = _dyadic_to_q(pb["band2_eps_max_from_e2_ub"], "upper")
            c_eff = _dyadic_to_q(pb["c_eff_scalar_lb"], "lower")
            _req(c_eff <= (Q(1) - eps_b2) * A_lb, f"E3 IR {sch}/{bname} c_eff exceeds (1-eps)*A_floor")

            # Exact pure-Fraction E2-derived IR loss replay INCLUDING b^4 and b^6 terms
            # AND exact finite-IR 2x2 matrix determinant replay on both matrix routes
            # (closes @nickel #10070, @calcite #10096, @krypton #10103, @cipher #10105(c)-(d)!):
            coeffs = eb["coefficients_exact"]
            cg_q = [Q(s) for s in coeffs["cg"]]
            cf_q = [Q(s) for s in coeffs["cf"]]
            ch_q = [Q(s) for s in coeffs["ch"]]
            c0_q = [Q(s) for s in coeffs["c0"]]
            cb_q = [Q(s) for s in coeffs["cb"]]
            Mg_ub = _dyadic_to_q(pb["M_g_ub"], "upper")
            Mf_ub = _dyadic_to_q(pb["M_f_ub"], "upper")
            Mh_ub = _dyadic_to_q(pb["M_h_ub"], "upper")
            M0_ub = _dyadic_to_q(pb["M_0_ub"], "upper")
            Mb_ub = _dyadic_to_q(pb["M_b_ub"], "upper")
            _req(Mg_ub >= _bernstein_sup_q(cg_q, eps_q), f"E3 IR {sch}/{bname} M_g_ub below exact Bernstein sup bound")
            _req(Mf_ub >= _bernstein_sup_q(cf_q, eps_q), f"E3 IR {sch}/{bname} M_f_ub below exact Bernstein sup bound")
            _req(Mh_ub >= _bernstein_sup_q(ch_q, eps_q), f"E3 IR {sch}/{bname} M_h_ub below exact Bernstein sup bound")
            _req(M0_ub >= _bernstein_sup_q(c0_q, eps_q), f"E3 IR {sch}/{bname} M_0_ub below exact Bernstein sup bound")
            _req(Mb_ub >= _bernstein_sup_q(cb_q, eps_q), f"E3 IR {sch}/{bname} M_b_ub below exact Bernstein sup bound")

            ome4_q = Q(1) - e2_q * e2_q
            nu_min_q = Q(e2["l_cut"] + 1) + Q(1, 2)
            bt = _dyadic_to_q(pb["b_tilde_max_lb"], "lower")
            bp = _dyadic_to_q(pb["b_phys_max_GeV_inv_lb"], "lower")
            nu_lb = _dyadic_to_q(pb["nu_all_x_ceiling_lb"], "lower")
            flr = _dyadic_to_q(pb["certified_scalar_floor_at_b_tilde_max_lb"], "lower")

            dconst_exact = (
                Mg_ub * e2_q / Q(2) * (Q(1) + e2_q) / ome2_sq_q
                + Mf_ub * e2_q / Q(2) * (Q(2) + e2_q + Q(4) * e2_q * e2_q) / (Q(2) * ome2_sq_q)
                + M0_ub * (e2_q * e2_q) / Q(4) * (Q(2) + Q(8) * e2_q) / ome2_sq_q
                + Mb_ub * (e2_q * e2_q) / Q(4) * (Q(2) + Q(8) * e2_q * e2_q) / (Q(4) * ome2_sq_q)
            )
            c_b4_exact = (
                M0_ub * (eps_q ** 6) / (Q(6) * ome2_q)
                + Mb_ub * (eps_q ** 8) / (Q(32) * ome2_q)
            ) / (Q(16) * nu_min_q * nu_min_q)
            c_b6_exact = (Mf_ub * (eps_q ** 8) / (Q(8) * ome4_q)) / (Q(64) * (nu_min_q ** 4))
            dtot_exact = dconst_exact + c_b4_exact * (bt ** 4) + c_b6_exact * (bt ** 6)

            dconst_ub = _dyadic_to_q(pb["delta_const_diag_ub"], "upper")
            dtot = _dyadic_to_q(pb["delta_tot_diag_at_b_tilde_max_ub"], "upper")
            _req(dconst_ub >= dconst_exact, f"E3 IR {sch}/{bname} delta_const_diag_ub below exact E2-derived IR loss")
            _req(dtot >= dtot_exact,
                 f"E3 IR {sch}/{bname} delta_tot_diag_ub below exact E2-derived IR loss (incl. b^4, b^6)")
            _req(bt > Q(eb["t3_b_tail"]), f"E3 IR {sch}/{bname} b_tilde <= b_tail")
            _req(flr <= c_eff / (bt ** 3), f"E3 IR {sch}/{bname} floor exceeds c_eff / b_tilde^3")
            _req(dtot < flr, f"E3 IR {sch}/{bname} IR truncation inequality violated: {dtot} >= {flr}")
            _req(bp <= bt / m_e_q, f"E3 IR {sch}/{bname} b_phys exceeds b_tilde / m_e")
            _req(nu_lb > 0 and nu_lb * u0_lo <= bt,
                 f"E3 IR {sch}/{bname} nu_all_x_ceiling_lb exceeds b_tilde / (2*asin(sqrt(x0)))")
            _req(type(pb.get("rlow_survives_finite_eps")) is bool and pb["rlow_survives_finite_eps"] is True,
                 f"E3 IR {sch}/{bname} rlow_survives_finite_eps not True")
            _req(type(pb.get("t3_band1_survives_finite_eps")) is bool and pb["t3_band1_survives_finite_eps"] is True,
                 f"E3 IR {sch}/{bname} t3_band1_survives_finite_eps not True")
            _req(type(pb.get("matrix_det_survives_at_b_tilde_max")) is bool and pb["matrix_det_survives_at_b_tilde_max"] is True,
                 f"E3 IR {sch}/{bname} matrix_det_survives_at_b_tilde_max not True")
            _req(type(pb.get("certified_ir_pass")) is bool and pb["certified_ir_pass"] is True,
                 f"E3 IR {sch}/{bname} certified_ir_pass not True")

            if eb["matrix_psd_certified"]:
                eps11p_q = _dyadic_to_q(pb["band2_eps11p_ub"], "upper")
                eps22_q = _dyadic_to_q(pb["band2_eps22_ub"], "upper")
                eps_h_q = _dyadic_to_q(pb["band2_eps_h_ub"], "upper")
                _req(Q(0) <= eps11p_q <= eps_b2 and Q(0) <= eps22_q <= eps_b2 and Q(0) <= eps_h_q <= eps_b2,
                     f"E3 IR {sch}/{bname} channel-resolved band2 eps out of [0, band2_eps_max]")
                pinned_ch = PINNED_BAND2_CHANNEL_BOUNDS.get(bname)
                _req(pinned_ch is not None, f"Missing external Band-2 channel pins for matrix benchmark {bname}")
                for ch_key, ch_val_q in (
                    ("band2_eps11p_ub", eps11p_q),
                    ("band2_eps22_ub", eps22_q),
                    ("band2_eps_h_ub", eps_h_q),
                ):
                    p_man, p_exp = pinned_ch[ch_key]
                    p_q = Q(int(p_man)) * (Q(2) ** p_exp)
                    _req(ch_val_q >= p_q, f"E3 IR {sch}/{bname} {ch_key} below externally pinned producer bound")
                dconst_h_exact = Mh_ub * (eps_q ** 3) / Q(3) * (Q(2) + e2_q) / (Q(4) * ome2_sq_q)
                c_b6_h_exact = (Mh_ub * (eps_q ** 9) / (Q(36) * ome4_q)) / (Q(64) * (nu_min_q ** 4))
                dtot_h_exact = dconst_h_exact + c_b6_h_exact * (bt ** 6)
                dconst_h_ub = _dyadic_to_q(pb["delta_const_h_ub"], "upper")
                dtot_h_ub = _dyadic_to_q(pb["delta_tot_h_at_b_tilde_max_ub"], "upper")
                _req(dconst_h_ub >= dconst_h_exact, f"E3 IR {sch}/{bname} delta_const_h_ub below exact bound")
                _req(dtot_h_ub >= dtot_h_exact, f"E3 IR {sch}/{bname} delta_tot_h_ub below exact bound")

                a11p_q = Q(3) * (cg_q[0] + cf_q[0]) - (cg_q[1] + cf_q[1])
                a22_q = Q(3) * cg_q[0] - cg_q[1]
                a12_q = Q(3, 2) * ch_q[0]
                A_href_ub = _sqrt_q_ub(a11p_q * a22_q)
                A1_eff_q = (Q(1) - eps11p_q) * a11p_q
                A2_eff_q = (Q(1) - eps22_q) * a22_q
                Ah_eff_ub = abs(a12_q) + eps_h_q * A_href_ub
                bt3 = bt ** 3
                k1_lb = A1_eff_q / bt3 - dtot
                k2_lb = A2_eff_q / bt3 - dtot
                kh_ub = Ah_eff_ub / bt3 + dtot_h_ub
                _req(k1_lb > 0 and k2_lb > 0 and (k1_lb * k2_lb > kh_ub * kh_ub),
                     f"E3 IR {sch}/{bname} finite-IR 2x2 matrix determinant violated at b_tilde_max")
            if min_bt is None or bt < min_bt:
                min_bt = bt
            if min_bp is None or bp < min_bp:
                min_bp = bp
            if min_nu is None or nu_lb < min_nu:
                min_nu = nu_lb

        _req(_dyadic_to_q(row["b_tilde_max_lb"], "lower") == min_bt, f"E3 IR {sch} top b_tilde != min")
        _req(_dyadic_to_q(row["b_phys_max_GeV_inv_lb"], "lower") == min_bp, f"E3 IR {sch} top b_phys != min")
        _req(_dyadic_to_q(row["nu_all_x_ceiling_lb"], "lower") == min_nu, f"E3 IR {sch} top nu_all_x != min")


def _verify_e4_replay(e4: dict[str, Any], gate: dict[str, Any]) -> None:
    st, reasons = V.grade_e4(e4, gate)
    _req(st == "CERTIFIED" and not reasons, f"Stage E4 failed gate: {st} {reasons}")
    _req(LEAN_FILE.is_file(), f"Missing Lean source {LEAN_FILE}")
    disk_sha = hashlib.sha256(LEAN_FILE.read_bytes()).hexdigest()
    _req(e4.get("lean_file_sha256") == disk_sha, "E4 lean_file_sha256 mismatch vs disk")
    src = LEAN_FILE.read_text(encoding="utf-8")
    imports = re.findall(r"^\s*import\s+([A-Za-z0-9_.]+)\s*$", src, flags=re.MULTILINE)
    theorems = re.findall(r"^\s*theorem\s+([A-Za-z0-9_]+)\b", src, flags=re.MULTILINE)
    code = re.sub(r"/-.*?-/", "", src, flags=re.DOTALL)
    code = re.sub(r"--[^\n]*", "", code)
    _req(imports == ["Init"], f"Lean disk imports != ['Init']: {imports}")
    _req(len(theorems) == e4["theorem_count"], "Lean disk theorem_count mismatch")
    _req(len(re.findall(r"\b(sorry|admit)\b", code)) == 0, "Lean disk contains sorry/admit")
    _req(len(re.findall(r"\bnative_decide\b", code)) == 0, "Lean disk contains native_decide")
    _req(len(re.findall(r"^\s*axiom\s+", code, flags=re.MULTILINE)) == 0, "Lean disk declares custom axiom")
    mres = e4.get("mutation_results")
    _req(isinstance(mres, list) and len(mres) == e4["mutations_total"], "E4 mutation_results len mismatch")
    _req(all(type(m.get("rejected")) is bool and m["rejected"] is True for m in mres), "E4 unrejected mutation")


def _verify_e5_figures_and_fonts(gate: dict[str, Any]) -> tuple[dict[str, Any], bool]:
    fa_path = RESULTS / "figure_font_audit.json"
    _req(fa_path.is_file(), "Missing results/figure_font_audit.json")
    fa = V.load_strict_json(fa_path)
    _req(type(fa.get("all_pdfs_arial_only")) is bool and fa["all_pdfs_arial_only"] is True,
         "figure_font_audit.json all_pdfs_arial_only not True")
    req_figs = gate["stage_thresholds"]["E5_packaging_and_honest_scope"]["required_figures"]
    for rel in req_figs:
        fp = LANE / rel
        _req(fp.is_file() and fp.stat().st_size > 1000, f"Figure missing or empty: {rel}")

    # Live pdffonts verification when available on PATH
    pdffonts_bin = shutil.which("pdffonts")
    if pdffonts_bin:
        for rel in req_figs:
            if not rel.endswith(".pdf"):
                continue
            proc = subprocess.run([pdffonts_bin, str(LANE / rel)], capture_output=True, text=True, check=True)
            lines = [ln for ln in proc.stdout.splitlines() if ln.strip()]
            fonts = [ln.split()[0] for ln in lines[2:]]
            _req(len(fonts) > 0 and all("Arial" in f for f in fonts), f"Live pdffonts non-Arial in {rel}: {fonts}")
    return fa, True


def build_handoff(
    *,
    preverified: tuple[dict[str, Any], dict[str, Any], dict[str, Any], dict[str, Any], dict[str, Any], dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Assemble wave25_handoff.json directly from verified E1..E5 artifacts."""
    if preverified is not None:
        gate, e1, e2, e3, e4, git_info = preverified
    else:
        gate = V.load_strict_json(LANE / "design_gate.json")
        e1 = V.load_strict_json(RESULTS / "e1_five_sum_rule_algebra.json")
        e2 = V.load_strict_json(RESULTS / "e2_wgc_matrix_allspin.json")
        e3 = V.load_strict_json(RESULTS / "e3_sm_rn_wgc_and_ir.json")
        e4 = V.load_strict_json(RESULTS / "lean_status.json")
        _verify_decisions_tsv()
        _verify_external_artifact_pins()
        _verify_e1_replay(e1, gate)
        _verify_e2_replay(e2, gate)
        _verify_e3_replay(e3, e2, gate)
        _verify_e4_replay(e4, gate)
        _verify_e5_figures_and_fonts(gate)
        hygiene_ok, hygiene_hits = _scan_hygiene()
        _req(hygiene_ok, f"Hygiene violations: {hygiene_hits}")
        git_ok, git_info = _check_git_provenance(gate)
        _req(git_ok, f"Git provenance check failed: {git_info}")

    th5 = gate["stage_thresholds"]["E5_packaging_and_honest_scope"]
    e5: dict[str, Any] = {
        "link1_pass_claimed": False,
        "link1_full_pass_granted": False,
        "figures_present_and_verified": True,
        "arial_only_pdf_fonts": True,
        "reproduce_check_passed": True,
        "leaf_tamper_100pct_caught": True,
        "zero_banned_tokens": True,
        "git_provenance_clean": True,
        "verified_figures": list(th5["required_figures"]),
    }
    verdict_obj = V.compute_verdict(gate, e1=e1, e2=e2, e3=e3, e4=e4, e5=e5)
    _req(verdict_obj["track_verdict"] == gate["verdict_classes"]["PASS"], f"Verdict not PASS: {verdict_obj}")

    # Compact verified summary of all 6 benchmarks (exact rationals + lossless outward dyadics)
    bench_summary: dict[str, Any] = {}
    for bn, b in e2["benchmarks"].items():
        row: dict[str, Any] = {
            "c1_eff_exact_rational": b["c1_eff_exact_rational"],
            "c1_eff_dyadic_ub": b["c1_eff_dyadic_ub"],
            "c0_raw_exact_rational": b["c0_raw_exact_rational"],
            "c0_raw_dyadic_lb": b["c0_raw_dyadic_lb"],
            "l_cut": b["l_cut"],
            "x0_rational": b["x0_rational"],
            "t3_b_tail": b["t3_b_tail"],
            "t3_band2_eps_max_ub": b["t3_band2_eps_max_ub"],
            "r_low_min_scalar_lb": b["r_low_min_scalar_lb"],
            "t2_min_scalar_lb": b["t2_min_scalar_lb"],
            "t3_min_scalar_lb": b["t3_min_scalar_lb"],
            "large_b_scalar_floor_lb": b["large_b_scalar_floor_lb"],
            "matrix_psd_certified": b["matrix_psd_certified"],
            "mu1_f_exact_zero": b["mu1_f_exact_zero"],
            "mu1_h_exact_zero": b["mu1_h_exact_zero"],
            "t4_spot_check_count": b["t4_spot_check_count"],
        }
        if b["matrix_psd_certified"]:
            row["r_low_min_det_lb"] = b["r_low_min_det_lb"]
            row["t2_min_det_lb"] = b["t2_min_det_lb"]
            row["t3_min_det_lb"] = b["t3_min_det_lb"]
            row["large_b_det_coeff_lb"] = b["large_b_det_coeff_lb"]
        bench_summary[bn] = row

    ir_summary: dict[str, Any] = {}
    for sch in ("H0_over_me", "1e-10", "1e-6"):
        r = e3["ir_impact_parameter_ceilings"][sch]
        ir_summary[sch] = {
            "m_IR_over_M_exact": r["m_IR_over_M_exact"],
            "limiting_benchmark": r["limiting_benchmark"],
            "b_tilde_max_lb": r["b_tilde_max_lb"],
            "b_phys_max_GeV_inv_lb": r["b_phys_max_GeV_inv_lb"],
            "nu_all_x_ceiling_lb": r["nu_all_x_ceiling_lb"],
            "a5_binding_lumen_r2_cap_tilde": r["a5_binding_lumen_r2_cap_tilde"],
            "a1c_min_b_tilde_exceeds_a5_binding_cap": r["a1c_min_b_tilde_exceeds_a5_binding_cap"],
        }

    artifact_shas = {
        "design_gate.json": hashlib.sha256((LANE / "design_gate.json").read_bytes()).hexdigest(),
        "verdict.py": hashlib.sha256((LANE / "verdict.py").read_bytes()).hexdigest(),
        "results/e1_five_sum_rule_algebra.json": hashlib.sha256((RESULTS / "e1_five_sum_rule_algebra.json").read_bytes()).hexdigest(),
        "results/e2_wgc_matrix_allspin.json": hashlib.sha256((RESULTS / "e2_wgc_matrix_allspin.json").read_bytes()).hexdigest(),
        "results/e3_sm_rn_wgc_and_ir.json": hashlib.sha256((RESULTS / "e3_sm_rn_wgc_and_ir.json").read_bytes()).hexdigest(),
        "results/lean_status.json": hashlib.sha256((RESULTS / "lean_status.json").read_bytes()).hexdigest(),
        "results/figure_font_audit.json": hashlib.sha256((RESULTS / "figure_font_audit.json").read_bytes()).hexdigest(),
        "lean/AuditA1cWgcMatrix.lean": hashlib.sha256(LEAN_FILE.read_bytes()).hexdigest(),
    }

    handoff: dict[str, Any] = {
        "schema_version": "wave25-a1c-wgc-matrix-handoff-v1",
        "track_id": gate["track_id"],
        "owner": gate["owner"],
        "branch": gate["branch"],
        "track_verdict": verdict_obj["track_verdict"],
        "stage_statuses": verdict_obj["stage_statuses"],
        "failure_reasons": verdict_obj["failure_reasons"],
        "link1_pass_claimed": False,
        "link1_full_pass_granted": False,
        "honest_scope_disclosures": list(th5["honest_scope_disclosures_required"]),
        "primary_reference": gate["primary_reference"]["arxiv_id"],
        "e1_summary": {
            "all_five_sum_rules_zero_residual": e1["all_five_sum_rules_zero_residual"],
            "ibeta2_3_printed_double_pole_confirmed": e1["ibeta2_3_printed_double_pole_confirmed"],
            "z2_x_z2_em_duality_verified": e1["z2_x_z2_em_duality_verified"],
            "tree_uv_completions_matched": e1["tree_uv_completions_matched"],
            "footnote16_sign_typo_recorded": e1["footnote16_sign_typo_recorded"],
            "spins_even_verified": e1["spins_even_verified"],
            "spins_odd_verified": e1["spins_odd_verified"],
        },
        "e2_summary": {
            "all_spin_t2_t3_custody": "independently_recertified_arb_633s_exact_semantic_match_swift_xenon_10311",
            "l_cut": e2["l_cut"],
            "x0_rational": e2["x0_rational"],
            "benchmarks": bench_summary,
            "matrix_det_mutation_control": {
                "certified": e2["matrix_det_mutation_control"]["certified"],
                "diagonals_still_positive": e2["matrix_det_mutation_control"]["diagonals_still_positive"],
                "rejected_as_expected": e2["matrix_det_mutation_control"]["rejected_as_expected"],
                "reason": e2["matrix_det_mutation_control"]["reason"],
                "witness_l": e2["matrix_det_mutation_control"]["witness_l"],
                "witness_det_ub": e2["matrix_det_mutation_control"]["witness_det_ub"],
            },
        },
        "e3_summary": {
            "pinned_sm_inputs_sha256": e3["pinned_sm_inputs_sha256"],
            "max_sm_recomp_rel_err": e3["max_sm_recomp_rel_err"],
            "all_sm_inside_all_benchmarks": e3["all_sm_inside_all_benchmarks"],
            "sm_hadronic_roster_names": sorted(e3["sm_hadronic_rosters"].keys()),
            "rn_wgc_c1_g2_f2_4beta": e2["benchmarks"]["full_rn_wgc_matrix"]["c1_eff_exact_rational"],
            "rn_wgc_c1_over_4_alpha12_beta": e3["sm_scales"]["M_eq_me_primary"]["benchmark_evals"]["full_rn_wgc_matrix"]["dual_normalizations"]["4alpha12_pm_beta_over_MP2_HMRV_Eq110_111"]["c1_over_4_exact_rational"],
            "lin_beta_c1_exact": e2["benchmarks"]["lin_beta_matrix"]["c1_eff_exact_rational"],
            "lin_beta_g2_eq_0_slice_sm_inside": e3["sm_scales"]["M_eq_me_primary"]["benchmark_evals"]["lin_beta_matrix"]["lin_beta_dual_formulations"]["g2_eq_0_slice_sm_inside"],
            "ir_impact_parameter_ceilings": ir_summary,
        },
        "e4_summary": {
            "lean_version": e4["lean_version"],
            "lean_file_sha256": e4["lean_file_sha256"],
            "imports": e4["imports"],
            "used_axioms": e4["used_axioms"],
            "theorem_count": e4["theorem_count"],
            "axiom_free_theorem_count": e4["axiom_free_theorem_count"],
            "mutations_total": e4["mutations_total"],
            "mutations_rejected": e4["mutations_rejected"],
            "zero_warnings": e4["zero_warnings"],
            "zero_sorry_or_admit": e4["zero_sorry_or_admit"],
            "zero_native_decide": e4["zero_native_decide"],
            "build_succeeded": e4["build_succeeded"],
        },
        "e5_summary": e5,
        "artifact_sha256": artifact_shas,
        "git_provenance": git_info,
    }
    return handoff


def verify_handoff_file(
    hp: Path,
    expected_handoff: dict[str, Any],
    gate: dict[str, Any],
) -> dict[str, Any]:
    """Fail-closed verification of a handoff JSON file on disk against verified E1..E5 artifacts."""
    _req(hp.is_file(), f"Missing handoff file {hp}")
    handoff = V.load_strict_json(hp)

    # Re-grade E5 + full verdict from handoff
    e5 = handoff.get("e5_summary")
    st5, r5 = V.grade_e5(e5, gate)
    _req(st5 == "CERTIFIED" and not r5, f"Stage E5 failed gate: {st5} {r5}")

    # Strict honest-scope disclosure enforcement (closes @swift-basalt #5685 / @swift-cipher #5730!)
    th5 = gate["stage_thresholds"]["E5_packaging_and_honest_scope"]
    _req(handoff.get("honest_scope_disclosures") == th5["honest_scope_disclosures_required"],
         "honest_scope_disclosures mismatch vs design_gate.json (#5685 guard)")
    _req(type(handoff.get("link1_pass_claimed")) is bool and handoff["link1_pass_claimed"] is False,
         "handoff link1_pass_claimed must be False")
    _req(type(handoff.get("link1_full_pass_granted")) is bool and handoff["link1_full_pass_granted"] is False,
         "handoff link1_full_pass_granted must be False")

    # Full exact parity check against freshly rebuilt handoff
    for key in (
        "schema_version",
        "track_id",
        "owner",
        "branch",
        "track_verdict",
        "stage_statuses",
        "failure_reasons",
        "link1_pass_claimed",
        "link1_full_pass_granted",
        "honest_scope_disclosures",
        "primary_reference",
        "e1_summary",
        "e2_summary",
        "e3_summary",
        "e4_summary",
        "e5_summary",
        "artifact_sha256",
    ):
        _req(_strict_json_equal(handoff.get(key), expected_handoff[key]),
             f"Handoff field {key!r} drifted (value or JSON type) from verified source artifacts")

    # Verify git_provenance block shape, cleanliness, and live fresh-parity inside a git worktree
    # (closes @swift-quartz #10304 / @helix #10167 / @basalt #10106/#10143):
    #   - Inside a git worktree: require mode == "git_worktree", strict JSON parity of
    #     required_ancestor / required_ancestor_ok / quarantined_rc / quarantine_clean / clean
    #     against live expected_handoff["git_provenance"], AND head == HEAD or real ancestor of HEAD.
    #   - Inside a standalone .git-less mirror: validate all stored git_provenance fields strictly
    #     (downstream intake binds the frozen handoff & E1-E3 SHA-256 digests alongside the commit).
    gp = handoff.get("git_provenance")
    exp_gp = expected_handoff.get("git_provenance", {})
    _req(isinstance(gp, dict) and type(gp.get("clean")) is bool and gp["clean"] is True,
         "Handoff git_provenance not clean")
    _req(gp.get("mode") in ("git_worktree", "standalone_mirror_no_git"),
         "Handoff git_provenance mode invalid")
    if exp_gp.get("mode") == "git_worktree":
        _req(gp.get("mode") == "git_worktree", "Handoff git_provenance mode must be git_worktree inside git worktree")
        for gk in ("required_ancestor", "required_ancestor_ok", "quarantined_rc", "quarantine_clean", "clean"):
            _req(
                _strict_json_equal(gp.get(gk), exp_gp.get(gk)),
                f"Handoff git_provenance.{gk} drifted from live git provenance check",
            )
    if gp.get("mode") == "git_worktree":
        _req(type(gp.get("head")) is str and bool(re.fullmatch(r"[0-9a-f]{40}", gp["head"])),
             "Handoff git_provenance head invalid")
        _req(gp["head"] != "0" * 40, "Handoff git_provenance head cannot be all-zero")
        if exp_gp.get("mode") == "git_worktree" and gp["head"] != exp_gp.get("head"):
            r_h = subprocess.run(
                ["git", "-C", str(LANE), "merge-base", "--is-ancestor", gp["head"], "HEAD"],
                capture_output=True, text=True, check=False,
            )
            _req(r_h.returncode == 0, f"Handoff git_provenance head {gp['head']} is not an ancestor of HEAD")
        _req(gp.get("required_ancestor") == gate["parent_baseline"]["required_ancestor"],
             "Handoff required_ancestor mismatch")
        _req(type(gp.get("required_ancestor_ok")) is bool and gp["required_ancestor_ok"] is True,
             "Handoff required_ancestor_ok not True")
        _req(type(gp.get("quarantine_clean")) is bool and gp["quarantine_clean"] is True,
             "Handoff quarantine_clean not True")
        q_rc_map = gp.get("quarantined_rc")
        _req(isinstance(q_rc_map, dict) and set(q_rc_map.keys()) == set(gate["parent_baseline"]["quarantined_commits_must_not_be_ancestors"]),
             "Handoff quarantined_rc key set mismatch")
        for qsha in gate["parent_baseline"]["quarantined_commits_must_not_be_ancestors"]:
            rc_v = q_rc_map.get(qsha)
            _req(type(rc_v) is int and rc_v == 1, f"Quarantined commit {qsha} rc != native int 1")

    return handoff


def check_all(handoff_path: Path | None = None) -> dict[str, Any]:
    """Run complete fail-closed pure-stdlib replay verification of E1..E5 and wave25_handoff.json."""
    gate = V.load_strict_json(LANE / "design_gate.json")
    e1 = V.load_strict_json(RESULTS / "e1_five_sum_rule_algebra.json")
    e2 = V.load_strict_json(RESULTS / "e2_wgc_matrix_allspin.json")
    e3 = V.load_strict_json(RESULTS / "e3_sm_rn_wgc_and_ir.json")
    e4 = V.load_strict_json(RESULTS / "lean_status.json")

    _verify_decisions_tsv()
    _verify_external_artifact_pins()
    _verify_e1_replay(e1, gate)
    _verify_e2_replay(e2, gate)
    _verify_e3_replay(e3, e2, gate)
    _verify_e4_replay(e4, gate)
    _verify_e5_figures_and_fonts(gate)

    hygiene_ok, hygiene_hits = _scan_hygiene()
    _req(hygiene_ok, f"Hygiene failure: {hygiene_hits}")
    git_ok, git_info = _check_git_provenance(gate)
    _req(git_ok, f"Git provenance failure: {git_info}")

    expected_handoff = build_handoff(preverified=(gate, e1, e2, e3, e4, git_info))
    hp = handoff_path if handoff_path is not None else HANDOFF
    return verify_handoff_file(hp, expected_handoff, gate)


def run_all() -> None:
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["OMP_NUM_THREADS"] = "1"
    subprocess.run([sys.executable, "-B", str(LANE / "audit_hmrv_5sum_algebra.py")], env=env, check=True)
    subprocess.run(
        ["uv", "run", "--offline", "--isolated", "--no-project", "--with", "python-flint", "--with", "mpmath",
         "python3", "-B", str(LANE / "certify_wgc_matrix_allspin.py")],
        env=env,
        check=True,
    )
    subprocess.run(
        ["uv", "run", "--offline", "--isolated", "--no-project", "--with", "python-flint",
         "python3", "-B", str(LANE / "certify_sm_rn_wgc_and_ir.py")],
        env=env,
        check=True,
    )
    subprocess.run([sys.executable, "-B", str(LANE / "lean_verify.py"), "--write"], env=env, check=True)
    subprocess.run([sys.executable, "-B", str(LANE / "figures" / "make_figures.py")], env=env, check=True)
    h = build_handoff()
    HANDOFF.write_text(json.dumps(h, indent=2) + "\n", encoding="utf-8")
    check_all()


def main() -> None:
    ap = argparse.ArgumentParser(description="Wave 25 Lane A1c fail-closed verifier and packager.")
    ap.add_argument("--check", action="store_true", help="Run full pure-stdlib replay verification.")
    ap.add_argument("--write-handoff", action="store_true", help="Write wave25_handoff.json and run --check.")
    ap.add_argument("--run-all", action="store_true", help="Re-run E1..E5, write handoff, and verify.")
    args = ap.parse_args()

    if args.run_all:
        run_all()
        print("A1c --run-all: PASS (A1C_UNCONDITIONAL_WGC_MATRIX_CERTIFIED)")
    elif args.write_handoff:
        h = build_handoff()
        HANDOFF.write_text(json.dumps(h, indent=2) + "\n", encoding="utf-8")
        check_all()
        print(f"A1c --write-handoff + --check: PASS ({h['track_verdict']})")
    else:
        h = check_all()
        print(f"A1c --check: PASS ({h['track_verdict']})")


if __name__ == "__main__":
    main()
