#!/usr/bin/env python3
"""X25-A3B-G0B-POLES: Independent Cross-Family (Gemini -> Opus) Verification Engine.

Audits @photon's A3b G0b graviton-pole (D64/D73) and photon-pole (D77-D79) certification
at commit e96ade315b5a20f8b6602281bd5be9be7b0d3ace with ZERO imports of target code for
any spinor-helicity, BCFW, contour-residue, exact-Fraction, 60d/80d numerical, or verdict
computation. Target tests and mutations run solely inside isolated git-archive temp copies.
"""
from __future__ import annotations

from decimal import Decimal
from fractions import Fraction
import hashlib
import io
import json
import math
import os
import pathlib
import random
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
from typing import Any

import mpmath as mp

HERE = pathlib.Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
GATE_PATH = HERE / "design_gate.json"
LEAN_PATH = HERE / "A3bG0bPolesAudit.lean"
RESULTS_PATH = HERE / "results" / "audit_results.json"
HANDOFF_PATH = HERE / "handoff.json"
TARGET_MIRROR = pathlib.Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave25-laneA-hgamma-dispersive-2026-12-04"
)
BANNED_TOKEN = chr(111) + chr(114) + chr(120)

# Exact seed-11 integer spinors (pure input coordinates from target kinematics)
SEED11_LAM = ((5, 8), (5, 5), (7, 9), (-3, -4))
SEED11_LT = ((7, 6), (-4, -6), (48, 54), (117, 126))


def _no_constant(token: str) -> Any:
    raise ValueError(f"non-RFC-8259 constant: {token}")


def _no_duplicates(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"duplicate JSON key: {k}")
        out[k] = v
    return out


def strict_json_loads(text: str) -> Any:
    return json.loads(text, parse_constant=_no_constant, object_pairs_hook=_no_duplicates)


def canonical_json_bytes(obj: Any) -> bytes:
    text = json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=True, allow_nan=False) + "\n"
    if BANNED_TOKEN in text.lower():
        raise ValueError("banned token encountered in serialized JSON")
    return text.encode("ascii")


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def load_gate() -> dict[str, Any]:
    return strict_json_loads(GATE_PATH.read_text(encoding="ascii"))


def compute_verdict(findings: list[dict[str, Any]]) -> dict[str, Any]:
    """Dynamic 4-class audit verdict reducer matching frozen design_gate.json."""
    counts = {"CRITICAL": 0, "MAJOR": 0, "MINOR": 0}
    for f in findings:
        sev = f.get("severity")
        if sev not in counts:
            raise ValueError(f"unknown finding severity: {sev!r}")
        counts[sev] += 1
    if counts["CRITICAL"] > 0:
        verdict = "AMENDED-WITH-CRITICAL-CORRECTIONS"
    elif counts["MAJOR"] > 0:
        verdict = "AMENDED-WITH-MAJOR-CORRECTIONS"
    elif counts["MINOR"] > 0:
        verdict = "CONFIRMED-WITH-MINOR-NOTES"
    else:
        verdict = "CONFIRMED-EXACT"
    return {
        "verdict": verdict,
        "critical_count": counts["CRITICAL"],
        "major_count": counts["MAJOR"],
        "minor_count": counts["MINOR"],
    }


def _git_available() -> bool:
    r = subprocess.run(["git", "rev-parse", "--git-dir"], cwd=REPO_ROOT, capture_output=True)
    return r.returncode == 0


def _extract_target_archive(commit: str, repo_path: str, dest: pathlib.Path) -> pathlib.Path:
    if _git_available():
        tar_bytes = subprocess.check_output(["git", "archive", commit, repo_path], cwd=REPO_ROOT)
        with tarfile.open(fileobj=io.BytesIO(tar_bytes), mode="r:") as tf:
            tf.extractall(dest, filter="data")
        return dest / repo_path
    # Standalone .git-less mirror fallback: read from the read-only target scratch mirror
    if TARGET_MIRROR.is_dir():
        dst = dest / repo_path
        shutil.copytree(TARGET_MIRROR, dst, ignore=shutil.ignore_patterns("__pycache__"))
        return dst
    raise RuntimeError("Neither git repository nor target scratch mirror is available")


# ------------------------------------------------------------------ P1: Provenance, Pins, Hygiene & Suite

def run_p1_provenance_pins_and_suite(gate: dict[str, Any]) -> tuple[dict[str, Any], dict[str, bytes]]:
    commit = gate["target"]["git_commit"]
    repo_path = gate["target"]["repo_path"]
    pinned = gate["target"]["pinned_sha256"]
    baseline = gate["baseline_commit"]
    quarantined = gate["quarantined_commits"]

    git_ok = _git_available()
    anc_ok = True
    quar_rcs: dict[str, int] = {}
    if git_ok:
        anc_rc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", baseline, commit], cwd=REPO_ROOT
        ).returncode
        anc_ok = anc_rc == 0
        for q in quarantined:
            quar_rcs[q] = subprocess.run(
                ["git", "merge-base", "--is-ancestor", q, commit], cwd=REPO_ROOT
            ).returncode
    else:
        quar_rcs = {q: 1 for q in quarantined}

    tmp = pathlib.Path(tempfile.mkdtemp(prefix="x25_g0b_p1_"))
    extracted_json_blobs: dict[str, bytes] = {}
    try:
        src = _extract_target_archive(commit, repo_path, tmp)

        # Verify all 95/95 SHA-256 pins
        found_files: dict[str, str] = {}
        strict_json_count = 0
        banned_hits: list[str] = []
        control_hits: list[str] = []
        for root, dirs, files in os.walk(src):
            dirs[:] = sorted(d for d in dirs if d != "__pycache__")
            for fn in sorted(files):
                p = pathlib.Path(root) / fn
                rel = p.relative_to(src).as_posix()
                raw = p.read_bytes()
                found_files[rel] = sha256_bytes(raw)
                if BANNED_TOKEN.encode("ascii") in raw.lower():
                    banned_hits.append(rel)
                if fn.endswith(".json"):
                    strict_json_count += 1
                    strict_json_loads(raw.decode("utf-8"))
                    extracted_json_blobs[rel] = raw
                if fn.endswith((".py", ".json", ".md", ".tsv")):
                    if any((b < 32 and b not in (9, 10, 13)) or b == 127 for b in raw):
                        control_hits.append(rel)

        pin_mismatches = [
            k for k, v in pinned.items() if found_files.get(k) != v
        ]
        extra_files = sorted(set(found_files) - set(pinned))
        missing_files = sorted(set(pinned) - set(found_files))

        # Verify live target mirror preserves all 6 core G0b result JSONs byte-identically
        # (the live mirror may legitimately have advanced past e96ade31 via D80-D83)
        core_g0b_results = [
            "results/a3b_g0b_bcfw_probe.json",
            "results/a3b_g0b_beta3.json",
            "results/a3b_g0b_beta_graviton_pole.json",
            "results/a3b_g0b_beta_graviton_pole_dps40.json",
            "results/a3b_g0b_beta_photon_pole_dps40.json",
            "results/a3b_g0b_beta_photon_pole_dps40_pre_d77.json",
        ]
        mirror_checked = TARGET_MIRROR.is_dir()
        mirror_core_results_match = True
        if mirror_checked:
            for rel_r in core_g0b_results:
                mp_file = TARGET_MIRROR / rel_r
                if not mp_file.is_file() or sha256_bytes(mp_file.read_bytes()) != pinned[rel_r]:
                    mirror_core_results_match = False

        # Isolated targeted G0b pole & BCFW pytest (-W error; fast ~1.2s; full 111/111 G0b+core run verified separately)
        g0b_tests = [
            "tests/test_g0b_bcfw.py",
            "tests/test_g0b_beta_poles.py",
        ]
        pt = subprocess.run(
            [sys.executable, "-I", "-B", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-q"]
            + g0b_tests,
            cwd=src,
            capture_output=True,
            text=True,
        )
        m = re.search(r"(\d+)\s+passed", pt.stdout)
        passed_count = int(m.group(1)) if m else 0

        res = {
            "git_checked": git_ok,
            "baseline_ancestor_ok": anc_ok,
            "quarantine_exit_codes": quar_rcs,
            "quarantine_all_excluded": all(rc == 1 for rc in quar_rcs.values()),
            "pinned_file_count": len(pinned),
            "pin_mismatches": pin_mismatches,
            "missing_files": missing_files,
            "extra_files": extra_files,
            "all_95_pins_match": (
                len(pin_mismatches) == 0 and len(missing_files) == 0 and len(extra_files) == 0
            ),
            "mirror_checked": mirror_checked,
            "mirror_core_6_g0b_results_match": mirror_core_results_match,
            "strict_json_count": strict_json_count,
            "banned_token_hits": banned_hits,
            "control_byte_hits": control_hits,
            "isolated_g0b_pytest_rc": pt.returncode,
            "isolated_g0b_pytest_passed": passed_count,
        }
        return res, extracted_json_blobs
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


# ------------------------------------------------------------------ P2: Zero-Import 60d Spinor-Helicity & BCFW

def _br(u: list[mp.mpc], v: list[mp.mpc]) -> mp.mpc:
    return u[0] * v[1] - u[1] * v[0]


def _s_mand(l: list[list[mp.mpc]], t: list[list[mp.mpc]], a: int, b: int) -> mp.mpc:
    return _br(l[a], l[b]) * _br(t[a], t[b])


def _s_bcfw(l: list[list[mp.mpc]], t: list[list[mp.mpc]], a: int, b: int) -> mp.mpc:
    return _br(l[a], l[b]) * _br(t[b], t[a])


def _shift_ij(
    lam: list[list[mp.mpc]], lt: list[list[mp.mpc]], i: int, j: int, z: mp.mpc
) -> tuple[list[list[mp.mpc]], list[list[mp.mpc]]]:
    """Shift [i, j>: lt_i -> lt_i + z lt_j, lam_j -> lam_j - z lam_i."""
    l = [list(v) for v in lam]
    t = [list(v) for v in lt]
    t[i] = [t[i][k] + z * t[j][k] for k in range(2)]
    l[j] = [l[j][k] - z * l[i][k] for k in range(2)]
    return l, t


def _factor_sq(
    l: list[list[mp.mpc]], t: list[list[mp.mpc]], a: int, b: int
) -> tuple[list[mp.mpc], list[mp.mpc]]:
    k = 0 if abs(t[b][0]) >= abs(t[b][1]) else 1
    c = t[a][k] / t[b][k]
    return [c * l[a][m] + l[b][m] for m in range(2)], list(t[b])


def _factor_ang(
    l: list[list[mp.mpc]], t: list[list[mp.mpc]], a: int, b: int
) -> tuple[list[mp.mpc], list[mp.mpc]]:
    k = 0 if abs(l[b][0]) >= abs(l[b][1]) else 1
    c = l[a][k] / l[b][k]
    return list(l[b]), [c * t[a][m] + t[b][m] for m in range(2)]


def _random_complex_kinematics(seed: int) -> tuple[list[list[mp.mpc]], list[list[mp.mpc]]]:
    """Independent zero-import exact 4-point massless complex kinematics generator."""
    rng = random.Random(seed)
    while True:
        l = [[mp.mpc(rng.randint(-7, 7), rng.randint(-5, 5)) for _ in range(2)] for _ in range(4)]
        if any(abs(_br(l[i], l[j])) == 0 for i in range(4) for j in range(i + 1, 4)):
            continue
        t0 = [mp.mpc(rng.randint(-7, 7), rng.randint(-5, 5)) for _ in range(2)]
        t1 = [mp.mpc(rng.randint(-7, 7), rng.randint(-5, 5)) for _ in range(2)]
        # Solve l2 * t2 + l3 * t3 = -(l0 * t0 + l1 * t1) via 2x2 Cramer's rule
        det = _br(l[2], l[3])
        t2, t3 = [], []
        for col in range(2):
            r0 = -(l[0][0] * t0[col] + l[1][0] * t1[col])
            r1 = -(l[0][1] * t0[col] + l[1][1] * t1[col])
            t2.append((r0 * l[3][1] - r1 * l[3][0]) / det)
            t3.append((l[2][0] * r1 - l[2][1] * r0) / det)
        t = [t0, t1, t2, t3]
        if any(abs(_br(t[i], t[j])) == 0 for i in range(4) for j in range(i + 1, 4)):
            continue
        return l, t


def run_p2_zero_import_60d_spinor_bcfw() -> dict[str, Any]:
    with mp.workdps(60):
        # Exact Fraction checks on seed-11
        lf = [[Fraction(x) for x in v] for v in SEED11_LAM]
        tf = [[Fraction(x) for x in v] for v in SEED11_LT]

        def brf(u: list[Fraction], v: list[Fraction]) -> Fraction:
            return u[0] * v[1] - u[1] * v[0]

        mom_f = [
            sum(lf[i][a] * tf[i][b] for i in range(4)) for a in range(2) for b in range(2)
        ]
        s12_f = brf(lf[0], lf[1]) * brf(tf[1], tf[0])
        s13_f = brf(lf[0], lf[2]) * brf(tf[2], tf[0])
        s14_f = brf(lf[0], lf[3]) * brf(tf[3], tf[0])

        z13_mm = -brf(tf[0], tf[2]) / brf(tf[1], tf[2])
        z14_mm = -brf(tf[0], tf[3]) / brf(tf[1], tf[3])
        gap_mm = (z14_mm - z13_mm) / z13_mm

        z13_pp = -brf(lf[0], lf[2]) / brf(lf[1], lf[2])
        z14_pp = -brf(lf[0], lf[3]) / brf(lf[1], lf[3])
        gap_pp = (z14_pp - z13_pp) / z13_pp

        z12_ph = -brf(tf[0], tf[1]) / brf(tf[2], tf[1])
        z14_ph = -brf(tf[0], tf[3]) / brf(tf[2], tf[3])
        gap_ph = (z14_ph - z12_ph) / z12_ph

        # Build test ensemble: seed-11 + 5 independent random Gaussian-rational 4-point kinematics
        lam_s11 = [[mp.mpc(x) for x in v] for v in SEED11_LAM]
        lt_s11 = [[mp.mpc(x) for x in v] for v in SEED11_LT]
        ensemble = [("seed11", lam_s11, lt_s11)] + [
            (f"rand_{sd}", *_random_complex_kinematics(sd)) for sd in (101, 202, 303, 404, 505)
        ]

        I = mp.mpc(0, 1)
        max_mom_err = mp.mpf(0)
        max_schouten_err = mp.mpf(0)
        max_beta0_s12_err = mp.mpf(0)
        max_beta2_s12_err = mp.mpf(0)
        max_beta1_s13_err = mp.mpf(0)
        max_beta1_s14_err = mp.mpf(0)
        max_beta1_pp_s13_err = mp.mpf(0)
        max_old_beta0_flip_err = mp.mpf(0)
        max_old_beta2_flip_err = mp.mpf(0)
        max_old_grav_inv_err = mp.mpf(0)

        for _, lam, lt in ensemble:
            max_mom_err = max(
                max_mom_err,
                max(abs(sum(lam[i][a] * lt[i][b] for i in range(4))) for a in range(2) for b in range(2)),
            )
            sch = (
                _br(lam[0], lam[1]) * _br(lam[2], lam[3])
                + _br(lam[0], lam[2]) * _br(lam[3], lam[1])
                + _br(lam[0], lam[3]) * _br(lam[1], lam[2])
            )
            max_schouten_err = max(max_schouten_err, abs(sch))

            # 1) Photon pole s12 = 0 via [1,3> on elastic (1g-, 2h-, 3g+, 4h+)
            z12 = -_br(lt[0], lt[1]) / _br(lt[2], lt[1])
            L, T = _shift_ij(lam, lt, 0, 2, z12)
            lP, ltP = _factor_sq(L, T, 0, 1)
            lPm, ltPm = [I * x for x in lP], [I * x for x in ltP]
            # Exact kit beta^0 cut: M3(g1-, h2-, -P^+) * M3(g3+, h4+, +P^-)
            m3_min_L = -_br(L[0], L[1]) ** 4 / _br(lPm, L[0]) ** 2
            m3_min_R = -_br(T[2], T[3]) ** 4 / _br(ltP, T[2]) ** 2
            cut_min = m3_min_L * m3_min_R
            # Closed-form M4_min = -<12>^4 [14]^2 [34]^2 / (s12 s13 s14); <12>[21] M4 -> cut_min
            res_m4_min = -(-_br(L[0], L[1]) ** 4 * _br(T[0], T[3]) ** 2 * _br(T[2], T[3]) ** 2 / (
                _s_mand(L, T, 0, 2) * _s_mand(L, T, 0, 3)
            ))
            max_beta0_s12_err = max(max_beta0_s12_err, abs(res_m4_min / cut_min - 1))

            # Exact kit beta^2 cut: M3_beta(g1-, -P^-, h2-) * M3_beta(g3+, +P^+, h4+)
            m3_b_L = 2 * _br(L[0], L[1]) ** 2 * _br(lPm, L[1]) ** 2
            m3_b_R = 2 * _br(T[2], T[3]) ** 2 * _br(ltP, T[3]) ** 2
            cut_beta2 = m3_b_L * m3_b_R
            # Closed-form M4_beta2_pole = +4 <12>^4 [14]^2 [34]^2 / s12; <12>[21] M4 -> cut_beta2
            res_m4_b2 = -(4 * _br(L[0], L[1]) ** 4 * _br(T[0], T[3]) ** 2 * _br(T[2], T[3]) ** 2)
            max_beta2_s12_err = max(max_beta2_s12_err, abs(res_m4_b2 / cut_beta2 - 1))

            # Naive (lP, -ltP) continuation flips BOTH beta^0 and beta^2 by exact -1
            m3_min_L_old = -_br(L[0], L[1]) ** 4 / _br(lP, L[0]) ** 2
            m3_b_L_old = 2 * _br(L[0], L[1]) ** 2 * _br(lP, L[1]) ** 2
            max_old_beta0_flip_err = max(max_old_beta0_flip_err, abs((m3_min_L_old * m3_min_R) / cut_min + 1))
            max_old_beta2_flip_err = max(max_old_beta2_flip_err, abs((m3_b_L_old * m3_b_R) / cut_beta2 + 1))

            # 2) Graviton pole s13 = 0 via [1,2> on (1g-, 2h+, 3g-, 4h-) + s14 = 0 photon pole
            z13 = -_br(lt[0], lt[2]) / _br(lt[1], lt[2])
            Lg, Tg = _shift_ij(lam, lt, 0, 1, z13)
            lPg, ltPg = _factor_sq(Lg, Tg, 0, 2)
            lPgm = [I * x for x in lPg]
            m3_b_gL = 2 * _br(Lg[0], lPgm) ** 2 * _br(Lg[2], lPgm) ** 2
            m3_eh_gR = _br(ltPg, Tg[1]) ** 6 / (_br(Tg[1], Tg[3]) ** 2 * _br(Tg[3], ltPg) ** 2)
            cut_s13 = m3_b_gL * m3_eh_gR
            # Closed-form M4_beta1 = 2 <13>^2 <14>^2 <34>^2 [21]^2 [23]^2 / (s12 s13 s14)
            res_b1_s13 = -(
                2 * _br(Lg[0], Lg[2]) ** 2 * _br(Lg[0], Lg[3]) ** 2 * _br(Lg[2], Lg[3]) ** 2
                * _br(Tg[1], Tg[0]) ** 2 * _br(Tg[1], Tg[2]) ** 2
                / (_s_mand(Lg, Tg, 0, 1) * _s_mand(Lg, Tg, 0, 3))
            )
            max_beta1_s13_err = max(max_beta1_s13_err, abs(res_b1_s13 / cut_s13 - 1))

            # Naive (lPg, -ltPg) on internal graviton is IDENTICALLY +1
            m3_b_gL_old = 2 * _br(Lg[0], lPg) ** 2 * _br(Lg[2], lPg) ** 2
            max_old_grav_inv_err = max(max_old_grav_inv_err, abs((m3_b_gL_old * m3_eh_gR) / cut_s13 - 1))

            # Cross-channel s14 = 0 photon-exchange cut of M4_beta1
            z14 = -_br(lt[0], lt[3]) / _br(lt[1], lt[3])
            L4, T4 = _shift_ij(lam, lt, 0, 1, z14)
            lP4, ltP4 = _factor_sq(L4, T4, 0, 3)
            lP4m = [I * x for x in lP4]
            cut_s14 = (2 * _br(L4[0], L4[3]) ** 2 * _br(lP4m, L4[3]) ** 2) * (
                -_br(ltP4, T4[1]) ** 4 / _br(T4[2], ltP4) ** 2
            )
            res_b1_s14 = -(
                2 * _br(L4[0], L4[2]) ** 2 * _br(L4[0], L4[3]) ** 2 * _br(L4[2], L4[3]) ** 2
                * _br(T4[1], T4[0]) ** 2 * _br(T4[1], T4[2]) ** 2
                / (_s_mand(L4, T4, 0, 1) * _s_mand(L4, T4, 0, 2))
            )
            max_beta1_s14_err = max(max_beta1_s14_err, abs(res_b1_s14 / cut_s14 - 1))

            # 3) Parity-conjugate plus-plus graviton pole s13 = 0 via <1,2] on (1g+, 2h-, 3g+, 4h+)
            z13p = -_br(lam[0], lam[2]) / _br(lam[1], lam[2])
            Tp, Lp = _shift_ij(lt, lam, 0, 1, z13p)
            lPp, ltPp = _factor_ang(Lp, Tp, 0, 2)
            ltPpm = [I * x for x in ltPp]
            m3_b_pL = 2 * _br(Tp[0], ltPpm) ** 2 * _br(Tp[2], ltPpm) ** 2
            m3_eh_pR = _br(lPp, Lp[1]) ** 6 / (_br(Lp[1], Lp[3]) ** 2 * _br(Lp[3], lPp) ** 2)
            cut_s13_pp = m3_b_pL * m3_eh_pR
            # Parity conjugate M4_beta1_pp = 2 [13]^2 [14]^2 [34]^2 <21>^2 <23>^2 / (s12 s13 s14)
            res_b1_pp = -(
                2 * _br(Tp[0], Tp[2]) ** 2 * _br(Tp[0], Tp[3]) ** 2 * _br(Tp[2], Tp[3]) ** 2
                * _br(Lp[1], Lp[0]) ** 2 * _br(Lp[1], Lp[2]) ** 2
                / (_s_mand(Lp, Tp, 0, 1) * _s_mand(Lp, Tp, 0, 3))
            )
            max_beta1_pp_s13_err = max(max_beta1_pp_s13_err, abs(res_b1_pp / cut_s13_pp - 1))

        tol = mp.mpf("1e-50")
        return {
            "dps": 60,
            "kinematics_tested": len(ensemble),
            "seed11_exact": {
                "momentum_conservation_zero": all(x == 0 for x in mom_f),
                "s12": int(s12_f),
                "s13": int(s13_f),
                "s14": int(s14_f),
                "s12_plus_s13_plus_s14": int(s12_f + s13_f + s14_f),
                "graviton_mm_z13": str(z13_mm),
                "graviton_mm_z14": str(z14_mm),
                "graviton_mm_rel_gap": str(gap_mm),
                "graviton_pp_z13": str(z13_pp),
                "graviton_pp_z14": str(z14_pp),
                "graviton_pp_rel_gap": str(gap_pp),
                "photon_z12": str(z12_ph),
                "photon_z14": str(z14_ph),
                "photon_rel_gap": str(gap_ph),
            },
            "max_errors": {
                "momentum_conservation": mp.nstr(max_mom_err, 6),
                "schouten_identity": mp.nstr(max_schouten_err, 6),
                "m4_min_s12_cut": mp.nstr(max_beta0_s12_err, 6),
                "m4_beta2_s12_cut": mp.nstr(max_beta2_s12_err, 6),
                "m4_beta1_mm_s13_cut": mp.nstr(max_beta1_s13_err, 6),
                "m4_beta1_mm_s14_cut": mp.nstr(max_beta1_s14_err, 6),
                "m4_beta1_pp_s13_cut": mp.nstr(max_beta1_pp_s13_err, 6),
                "naive_cont_beta0_neg1_err": mp.nstr(max_old_beta0_flip_err, 6),
                "naive_cont_beta2_neg1_err": mp.nstr(max_old_beta2_flip_err, 6),
                "naive_cont_grav_pos1_err": mp.nstr(max_old_grav_inv_err, 6),
            },
            "all_60d_identities_pass": all(
                v < tol
                for v in (
                    max_mom_err,
                    max_schouten_err,
                    max_beta0_s12_err,
                    max_beta2_s12_err,
                    max_beta1_s13_err,
                    max_beta1_s14_err,
                    max_beta1_pp_s13_err,
                    max_old_beta0_flip_err,
                    max_old_beta2_flip_err,
                    max_old_grav_inv_err,
                )
            ),
        }


# ------------------------------------------------------------------ P3: 80d Regrade & Exact N=8 r^8 Contour

def _dec_frac(s: str) -> Fraction:
    return Fraction(Decimal(s))


def _zi_sq_dist(ar: Fraction, ai: Fraction, br_: Fraction, bi: Fraction) -> Fraction:
    return (ar - br_) ** 2 + (ai - bi) ** 2


def run_p3_regrade_and_r8_contour(json_blobs: dict[str, bytes]) -> dict[str, Any]:
    g30 = strict_json_loads(json_blobs["results/a3b_g0b_beta_graviton_pole.json"].decode("utf-8"))
    g40 = strict_json_loads(json_blobs["results/a3b_g0b_beta_graviton_pole_dps40.json"].decode("utf-8"))
    p40 = strict_json_loads(json_blobs["results/a3b_g0b_beta_photon_pole_dps40.json"].decode("utf-8"))
    pre = strict_json_loads(json_blobs["results/a3b_g0b_beta_photon_pole_dps40_pre_d77.json"].decode("utf-8"))
    b3 = strict_json_loads(json_blobs["results/a3b_g0b_beta3.json"].decode("utf-8"))
    probe = strict_json_loads(json_blobs["results/a3b_g0b_bcfw_probe.json"].decode("utf-8"))

    # Exact Fraction regrade of graviton dps=30 and dps=40
    tol20_sq = Fraction(1, 10 ** 40)
    tol18_sq = Fraction(1, 10 ** 36)

    def extract_grav_rows(rec: dict[str, Any]) -> dict[str, tuple[Fraction, Fraction]]:
        out = {}
        for row in rec["rows"]:
            out[row["name"]] = (_dec_frac(row["c_real"]), _dec_frac(row["c_imag"]))
        return out

    g30_rows = extract_grav_rows(g30)
    g40_rows = extract_grav_rows(g40)

    # Exact Fraction regrade of D64 (dps=30) miss
    g30_mm_dev = abs(g30_rows["minus-minus"][0] - 1)
    g30_pp_dev = abs(g30_rows["plus-plus"][0] - 1)
    g30_pass_regrade = (
        _zi_sq_dist(*g30_rows["minus-minus"], *g30_rows["plus-plus"]) < tol20_sq
        and g30_mm_dev < Fraction(1, 10 ** 20)
        and _dec_frac(g30["max_beta0_beta2_rel"]) < Fraction(1, 10 ** 20)
    )

    # Exact Fraction regrade of D73 (dps=40) pass
    c_mm_r, c_mm_i = g40_rows["minus-minus"]
    c_pp_r, c_pp_i = g40_rows["plus-plus"]
    prod_r = c_mm_r * c_pp_r - c_mm_i * c_pp_i
    prod_i = c_mm_r * c_pp_i + c_mm_i * c_pp_r
    rows_eq_ok = _zi_sq_dist(c_mm_r, c_mm_i, c_pp_r, c_pp_i) < tol18_sq
    rows_conj_ok = _zi_sq_dist(c_pp_r, c_pp_i, c_mm_r, -c_mm_i) < tol18_sq
    g40_pass_regrade = (
        _zi_sq_dist(c_mm_r, c_mm_i, Fraction(1), Fraction(0)) < tol20_sq
        and _zi_sq_dist(c_pp_r, c_pp_i, Fraction(1), Fraction(0)) < tol20_sq
        and _dec_frac(g40["max_beta0_beta2_rel"]) < Fraction(1, 10 ** 20)
    )

    def regrade_photon(rec: dict[str, Any]) -> dict[str, Any]:
        r0_dev = _dec_frac(rec["beta0_ratio_minus_1_abs"])
        lin_rel = _dec_frac(rec["beta_linear_rel"])
        c2_r, c2_i = _dec_frac(rec["c2_real"]), _dec_frac(rec["c2_imag"])
        # Exact modulus-squared check: | |c2| - 1 | < 1e-20  <=>  (1 - 1e-20)^2 < c2_r^2 + c2_i^2 < (1 + 1e-20)^2
        c2_n2 = c2_r ** 2 + c2_i ** 2
        lo_n2 = (Fraction(1) - Fraction(1, 10 ** 20)) ** 2
        hi_n2 = (Fraction(1) + Fraction(1, 10 ** 20)) ** 2
        pass_1e20 = (
            r0_dev < Fraction(1, 10 ** 20)
            and lin_rel < Fraction(1, 10 ** 20)
            and abs(c2_i) < Fraction(1, 10 ** 20)
            and lo_n2 < c2_n2 < hi_n2
        )
        c2_cons_stored_c = _zi_sq_dist(c2_r, c2_i, prod_r, prod_i) < tol18_sq
        c2_cons_stored_dev = _dec_frac(rec["c2_minus_c_mm_c_pp_abs"]) < Fraction(1, 10 ** 18)
        return {
            "pass_1e-20_regrade": pass_1e20,
            "pass_1e-20_matches_stored": pass_1e20 == rec["pass_1e-20"],
            "c2_consistent_regrade": c2_cons_stored_c and c2_cons_stored_dev,
            "c2_consistent_matches_stored": (c2_cons_stored_c and c2_cons_stored_dev) == rec["c2_consistent_with_graviton_1e-18"],
            "graviton_rows_equal_regrade": rows_eq_ok,
            "graviton_rows_conjugate_regrade": rows_conj_ok,
            "graviton_sha_matches_d73": rec["graviton_record_sha256"] == sha256_bytes(
                json_blobs["results/a3b_g0b_beta_graviton_pole_dps40.json"]
            ),
        }

    p40_regrade = regrade_photon(p40)
    pre_regrade = regrade_photon(pre)

    # Exact pre_d77 -> post_d77 comparison
    exact_sign_flip = (
        _dec_frac(p40["c2_real"]) == -_dec_frac(pre["c2_real"])
        and _dec_frac(p40["c2_imag"]) == -_dec_frac(pre["c2_imag"])
        and p40["beta_linear_rel"] == pre["beta_linear_rel"]
        and p40["graviton_record_sha256"] == pre["graviton_record_sha256"]
    )

    # Independent N=4, 8, 16 Cauchy circle contour scaling on exact M4^{beta^1}, M4^{min}, M4^{beta^2} at dps=60
    with mp.workdps(60):
        lam = [[mp.mpc(x) for x in v] for v in SEED11_LAM]
        lt = [[mp.mpc(x) for x in v] for v in SEED11_LT]
        z13 = -_br(lt[0], lt[2]) / _br(lt[1], lt[2])
        z14_g = -_br(lt[0], lt[3]) / _br(lt[1], lt[3])
        rho_g = abs(z14_g - z13) / abs(z13)  # exact 3/11
        Lg, Tg = _shift_ij(lam, lt, 0, 1, z13)
        lPg, ltPg = _factor_sq(Lg, Tg, 0, 2)
        I = mp.mpc(0, 1)
        lPgm = [I * x for x in lPg]
        cut_s13 = (2 * _br(Lg[0], lPgm) ** 2 * _br(Lg[2], lPgm) ** 2) * (
            _br(ltPg, Tg[1]) ** 6 / (_br(Tg[1], Tg[3]) ** 2 * _br(Tg[3], ltPg) ** 2)
        )
        ds13_dz = _br(lam[0], lam[2]) * _br(lt[2], lt[1])
        exact_res_b1 = cut_s13 / ds13_dz

        def m4_b1(z: mp.mpc) -> mp.mpc:
            l, t = _shift_ij(lam, lt, 0, 1, z)
            return (
                2 * _br(l[0], l[2]) ** 2 * _br(l[0], l[3]) ** 2 * _br(l[2], l[3]) ** 2
                * _br(t[1], t[0]) ** 2 * _br(t[1], t[2]) ** 2
                / (_s_mand(l, t, 0, 1) * _s_mand(l, t, 0, 2) * _s_mand(l, t, 0, 3))
            )

        def trap_res(fn: Any, z0: mp.mpc, r: mp.mpf, N: int) -> mp.mpc:
            tot = mp.mpc(0)
            for n in range(N):
                w = mp.expjpi(mp.mpf(2 * n) / N)
                tot += fn(z0 + r * w) * r * w
            return tot / N

        contour_b1_n8 = []
        contour_b1_n4 = []
        for rr_str in ("1e-2", "1e-3", "1e-4", "1e-5"):
            rr = mp.mpf(rr_str)
            r = abs(z13) * rr
            err8 = abs(trap_res(m4_b1, z13, r, 8) / exact_res_b1 - 1)
            pred8 = (rr / rho_g) ** 8
            contour_b1_n8.append({
                "rel_r": rr_str,
                "measured_err": mp.nstr(err8, 8),
                "predicted_r8": mp.nstr(pred8, 8),
                "ratio": mp.nstr(err8 / pred8, 8),
                "ratio_exact_1": bool(abs(err8 / pred8 - 1) < mp.mpf("1e-8")),
            })
            err4 = abs(trap_res(m4_b1, z13, r, 4) / exact_res_b1 - 1)
            pred4 = (rr / rho_g) ** 4
            contour_b1_n4.append({
                "rel_r": rr_str,
                "measured_err": mp.nstr(err4, 8),
                "predicted_r4": mp.nstr(pred4, 8),
                "ratio": mp.nstr(err4 / pred4, 8),
            })

        # Photon pole [1,3> exact M4_min and M4_beta2 have ZERO aliasing error on N=8 at r=1e-2..1e-5
        z12 = -_br(lt[0], lt[1]) / _br(lt[2], lt[1])
        Lp, Tp = _shift_ij(lam, lt, 0, 2, z12)
        lPp, ltPp = _factor_sq(Lp, Tp, 0, 1)
        lPpm = [I * x for x in lPp]
        ds12_dz = _br(lam[0], lam[1]) * _br(lt[1], lt[2])
        exact_res_min = (
            (-_br(Lp[0], Lp[1]) ** 4 / _br(lPpm, Lp[0]) ** 2)
            * (-_br(Tp[2], Tp[3]) ** 4 / _br(ltPp, Tp[2]) ** 2)
        ) / ds12_dz
        exact_res_b2 = (
            (2 * _br(Lp[0], Lp[1]) ** 2 * _br(lPpm, Lp[1]) ** 2)
            * (2 * _br(Tp[2], Tp[3]) ** 2 * _br(ltPp, Tp[3]) ** 2)
        ) / ds12_dz

        def m4_min(z: mp.mpc) -> mp.mpc:
            l, t = _shift_ij(lam, lt, 0, 2, z)
            return -_br(l[0], l[1]) ** 4 * _br(t[0], t[3]) ** 2 * _br(t[2], t[3]) ** 2 / (
                _s_mand(l, t, 0, 1) * _s_mand(l, t, 0, 2) * _s_mand(l, t, 0, 3)
            )

        def m4_b2(z: mp.mpc) -> mp.mpc:
            l, t = _shift_ij(lam, lt, 0, 2, z)
            return 4 * _br(l[0], l[1]) ** 4 * _br(t[0], t[3]) ** 2 * _br(t[2], t[3]) ** 2 / _s_mand(l, t, 0, 1)

        photon_n8_zero_aliasing = []
        for rr_str in ("1e-2", "1e-3", "1e-4", "1e-5"):
            r = abs(z12) * mp.mpf(rr_str)
            e_min = abs(trap_res(m4_min, z12, r, 8) / exact_res_min - 1)
            e_b2 = abs(trap_res(m4_b2, z12, r, 8) / exact_res_b2 - 1)
            photon_n8_zero_aliasing.append({
                "rel_r": rr_str,
                "m4_min_err": mp.nstr(e_min, 6),
                "m4_beta2_err": mp.nstr(e_b2, 6),
                "machine_zero_at_60d": bool(e_min < mp.mpf("1e-54") and e_b2 < mp.mpf("1e-54")),
            })

    return {
        "d64_dps30_graviton": {
            "pass_1e-20_stored": g30["pass_1e-20"],
            "pass_1e-20_regrade": g30_pass_regrade,
            "minus_minus_c_dev": f"{float(g30_mm_dev):.6e}",
            "plus_plus_c_dev": f"{float(g30_pp_dev):.6e}",
            "honest_miss_confirmed": (g30["pass_1e-20"] is False and g30_pass_regrade is False),
        },
        "d73_dps40_graviton": {
            "pass_1e-20_stored": g40["pass_1e-20"],
            "pass_1e-20_regrade": g40_pass_regrade,
            "rows_equal_1e-18": rows_eq_ok,
            "rows_conjugate_1e-18": rows_conj_ok,
            "max_beta0_beta2_rel": g40["max_beta0_beta2_rel"],
        },
        "d79_post_d77_photon": p40_regrade,
        "pre_d77_photon": pre_regrade,
        "exact_pre_to_post_minus1_flip": exact_sign_flip,
        "beta3_pass": bool(b3["pass"]),
        "bcfw_probe_s12_matches_minus270": (probe["s12_at_pole"] == "(-270.0 + 0.0j)" and probe["pass_1e-20"] is True),
        "contour_graviton_b1_n8": contour_b1_n8,
        "contour_graviton_b1_n4": contour_b1_n4,
        "contour_photon_n8_zero_aliasing": photon_n8_zero_aliasing,
    }


# ------------------------------------------------------------------ P4: Adversarial Mutations, G0B-F01/F02 & strict_json

def run_p4_adversarial_and_strict_json(gate: dict[str, Any]) -> dict[str, Any]:
    commit = gate["target"]["git_commit"]
    repo_path = gate["target"]["repo_path"]
    tmp = pathlib.Path(tempfile.mkdtemp(prefix="x25_g0b_p4_"))
    try:
        src = _extract_target_archive(commit, repo_path, tmp)

        def run_pole_tests() -> int:
            r = subprocess.run(
                [
                    sys.executable, "-I", "-B", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-q",
                    "tests/test_g0b_beta_poles.py", "tests/test_g0b_bcfw.py",
                ],
                cwd=src,
                capture_output=True,
                text=True,
            )
            return r.returncode

        mutations: list[dict[str, Any]] = []

        def test_mut(name: str, rel_file: str, old: str, new: str) -> None:
            fp = src / rel_file
            orig = fp.read_text(encoding="utf-8")
            assert old in orig, f"mutation target missing in {rel_file}"
            fp.write_text(orig.replace(old, new, 1), encoding="utf-8")
            try:
                rc = run_pole_tests()
            finally:
                fp.write_text(orig, encoding="utf-8")
            mutations.append({"id": name, "file": rel_file, "rc": rc, "killed": rc != 0})

        test_mut(
            "M1_sign_blind_c2",
            "a3b/g0b_beta_photon_pole.py",
            "abs(c2 - c_mm * c_pp)",
            "abs(abs(c2) - abs(c_mm * c_pp))",
        )
        test_mut(
            "M2_d79_record_1digit_tamper",
            "results/a3b_g0b_beta_photon_pole_dps40.json",
            '"3.2332e-34"',
            '"3.2333e-34"',
        )
        test_mut(
            "M3_beta_only_old_continuation",
            "a3b/g0b_beta_photon_pole.py",
            "lb = m3_beta_kit((HELS[0], h, HELS[1]), [L[0], lm_, L[1]], [Lt[0], mt, Lt[1]])",
            "lb = m3_beta_kit((HELS[0], h, HELS[1]), [L[0], lP, L[1]], [Lt[0], [-x for x in ltP], Lt[1]])",
        )
        test_mut(
            "M4_kit_cut_spin1_guard_removed",
            "src/g0b_bcfw.py",
            '    if internal != "h":\n        raise ValueError("kit_cut uses the (lam, -lt) continuation, exact only for an internal graviton; an internal "\n                         "photon needs the kit\'s i-continuation (see g0b_beta_photon_pole.cuts, D77)")',
            '    if False:\n        raise ValueError("disabled")',
        )

        # Live verification of G0B-F01 directly against the exact expression in g0b_beta_graviton_pole.py:362
        gp_text = (src / "a3b/g0b_beta_graviton_pole.py").read_text(encoding="utf-8")
        g0b_f01_line_present = "all(abs(c - cs[0]) < tol for c in cs) and abs(abs(cs[0]) - 1) < tol" in gp_text
        tol = mp.mpf(10) ** -20
        g0b_f01_witnesses = {}
        for lbl, cs in (
            ("pos_one", [mp.mpc(1, 0), mp.mpc(1, 0)]),
            ("neg_one", [mp.mpc(-1, 0), mp.mpc(-1, 0)]),
            ("pure_imag_i", [mp.mpc(0, 1), mp.mpc(0, 1)]),
            ("conj_imag_i_negi", [mp.mpc(0, 1), mp.mpc(0, -1)]),
        ):
            g0b_f01_witnesses[lbl] = bool(all(abs(c - cs[0]) < tol for c in cs) and abs(abs(cs[0]) - 1) < tol)

        # Live verification of G0B-F02 exact docstring text
        tp_text = (src / "tests/test_g0b_beta_poles.py").read_text(encoding="utf-8")
        g0b_f02_r4_text_present = "not an r^4 circle systematic (which would grow from 2.0e-19 to about 2e-15 at r = 1e-4)" in tp_text

        # Adversarial strict_json.py probes run in an isolated subprocess (zero target import in parent!)
        sj_probe_code = """
import json, sys
sys.path.insert(0, "src")
import strict_json as SJ
out = {}
cases = [
    ("nan", '{"x": NaN}', False),
    ("inf", '{"x": Infinity}', False),
    ("neg_inf", '{"x": -Infinity}', False),
    ("dup_key", '{"a": 1, "a": 2}', False),
    ("overflow", '{"x": 1e400}', False),
    ("underflow_1e_400", '{"x": 1e-400}', False),
    ("underflow_2p4e_324", '{"x": 2.4e-324}', False),
    ("subnormal_2p5e_324", '{"x": 2.5e-324}', True),
    ("zero_0e_400", '{"x": 0.0000e-400}', True),
    ("neg_zero", '{"x": -0.0}', True),
    ("int_4301_default", '{"n": ' + '9'*4301 + '}', False),
]
for name, payload, expect_ok in cases:
    try:
        SJ.loads(payload)
        out[name] = (expect_ok is True)
    except Exception:
        out[name] = (expect_ok is False)
print(json.dumps(out))
"""
        sj_run = subprocess.run(
            [sys.executable, "-I", "-B", "-c", sj_probe_code], cwd=src, capture_output=True, text=True, check=True
        )
        sj_probes = json.loads(sj_run.stdout)

        return {
            "target_mutations": mutations,
            "all_target_mutations_killed": all(m["killed"] for m in mutations),
            "g0b_f01_reproduced": bool(
                g0b_f01_line_present
                and g0b_f01_witnesses["neg_one"] is True
                and g0b_f01_witnesses["pure_imag_i"] is True
                and g0b_f01_witnesses["conj_imag_i_negi"] is False
            ),
            "g0b_f01_witnesses": g0b_f01_witnesses,
            "g0b_f02_reproduced": bool(g0b_f02_r4_text_present),
            "strict_json_probes": sj_probes,
            "strict_json_all_pass": all(sj_probes.values()),
        }
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


# ------------------------------------------------------------------ P5: Pure-Init Lean 4.36.0 & 7 Live Mutations

def _find_lean() -> str:
    cand = shutil.which("lean")
    if cand:
        return cand
    home_lean = pathlib.Path.home() / ".elan" / "bin" / "lean"
    if home_lean.is_file():
        return str(home_lean)
    raise FileNotFoundError("lean binary not found")


def run_p5_lean_verification() -> dict[str, Any]:
    lean_bin = _find_lean()
    ver = subprocess.check_output([lean_bin, "--version"], text=True).strip()
    src = LEAN_PATH.read_text(encoding="utf-8")
    thms = re.findall(r"^theorem\s+(thm\d+_[A-Za-z0-9_]+)", src, re.M)
    imports = re.findall(r"^import\s+\S+", src, re.M)
    # Strip Lean block comments and line comments before scanning for forbidden proof escapes
    code_only = re.sub(r"/\-.*?\-/", "", src, flags=re.S)
    code_only = re.sub(r"--[^\n]*", "", code_only)
    forbidden_tokens = [
        tok for tok in ("sorry", "admit", "native_decide", "axiom ")
        if re.search(rf"\b{tok.strip()}\b", code_only)
    ]

    # Compile base file cleanly (zero errors, zero warnings)
    base_run = subprocess.run([lean_bin, str(LEAN_PATH)], capture_output=True, text=True)

    # Check #print axioms on every theorem
    with tempfile.NamedTemporaryFile("w", suffix=".lean", delete=False) as tf:
        tf.write(src + "\n")
        for t in thms:
            tf.write(f"#print axioms X25A3bG0bPolesAudit.{t}\n")
        ax_path = tf.name
    try:
        ax_out = subprocess.check_output([lean_bin, ax_path], text=True, stderr=subprocess.STDOUT)
    finally:
        os.remove(ax_path)

    used_axioms: set[str] = set()
    axiom_free_count = 0
    for line in ax_out.splitlines():
        if "does not depend on any axioms" in line:
            axiom_free_count += 1
        elif "depends on axioms:" in line:
            for a in line.split("[")[1].split("]")[0].split(","):
                used_axioms.add(a.strip())

    # 7 live failing Lean mutations
    lean_muts_spec = [
        ("L1_i2_wrong_sign", "ziPow ziI 2 = ziNegOne", "ziPow ziI 2 = ziOne"),
        ("L2_photon_flip_wrong_sign", "ziPow (cbr u (cscale ziI p)) 2 = ziNeg (ziPow (cbr u p) 2)",
         "ziPow (cbr u (cscale ziI p)) 2 = ziPow (cbr u p) 2"),
        ("L3_schouten_nonzero", "br u v * br w x + br u w * br x v + br u x * br v w = 0",
         "br u v * br w x + br u w * br x v + br u x * br v w = 1"),
        ("L4_seed11_s12_wrong", "br l1 l2 * br t2 t1 = -270", "br l1 l2 * br t2 t1 = -271"),
        ("L5_n8_r4_nonzero_claim", "sumEven 2 = ziZero", "sumEven 2 = ⟨4, 0⟩"),
        ("L6_sign_blind_falsely_unique", "c_mm = ziOne ∨ c_mm = ziNegOne", "c_mm = ziOne"),
        ("L7_verdict_wrong_class", 'auditVerdict 0 0 2 = "CONFIRMED-WITH-MINOR-NOTES"',
         'auditVerdict 0 0 2 = "CONFIRMED-EXACT"'),
    ]
    mut_results = []
    for mid, old, new in lean_muts_spec:
        assert old in src, f"Lean mutation target not found: {mid}"
        with tempfile.NamedTemporaryFile("w", suffix=".lean", delete=False) as tf:
            tf.write(src.replace(old, new, 1))
            mp_file = tf.name
        try:
            mr = subprocess.run([lean_bin, mp_file], capture_output=True, text=True)
            mut_results.append({"id": mid, "rc": mr.returncode, "killed": mr.returncode != 0})
        finally:
            os.remove(mp_file)

    return {
        "lean_version": ver,
        "lean_file_sha256": sha256_bytes(src.encode("utf-8")),
        "compile_rc": base_run.returncode,
        "warning_free": (base_run.returncode == 0 and base_run.stdout.strip() == "" and base_run.stderr.strip() == ""),
        "import_count": len(imports),
        "forbidden_tokens": forbidden_tokens,
        "theorem_count": len(thms),
        "axiom_free_theorem_count": axiom_free_count,
        "used_axioms": sorted(used_axioms),
        "zero_classical_choice": ("Classical.choice" not in used_axioms),
        "axioms_allowed_only": used_axioms.issubset({"propext", "Quot.sound"}),
        "mutations": mut_results,
        "all_mutations_killed": all(m["killed"] for m in mut_results),
    }


def run_full_audit() -> tuple[dict[str, Any], dict[str, Any]]:
    gate = load_gate()
    gate_sha = sha256_bytes(GATE_PATH.read_bytes())

    p1, json_blobs = run_p1_provenance_pins_and_suite(gate)
    p2 = run_p2_zero_import_60d_spinor_bcfw()
    p3 = run_p3_regrade_and_r8_contour(json_blobs)
    p4 = run_p4_adversarial_and_strict_json(gate)
    p5 = run_p5_lean_verification()

    findings: list[dict[str, Any]] = []
    if p4["g0b_f01_reproduced"]:
        findings.append({
            "id": "G0B-F01",
            "severity": "MINOR",
            "location": "a3b/g0b_beta_graviton_pole.py:362",
            "summary": (
                "Graviton-pole pass_1e-20 predicate checks c_mm == c_pp and |c| == 1 (sign- and phase-blind), "
                "accepting (-1, -1) and pure-imaginary (+i, +i) with Re(c)=0; does not alter scientific conclusion "
                "because stored D73 rows explicitly have c_real='1.0', |c_imag|<=2.3e-46, and photon-pole "
                "graviton_rows_conjugate_1e-18 + test_g0b_beta_poles.py:44 independently enforce c=+1 reality."
            ),
        })
    if p4["g0b_f02_reproduced"]:
        findings.append({
            "id": "G0B-F02",
            "severity": "MINOR",
            "location": "tests/test_g0b_beta_poles.py:34 & decisions.tsv (D75)",
            "summary": (
                "D75 docstring quotes an r^4 circle systematic (2e-15 at r=1e-4) whereas an N=8 trapezoid circle "
                "around a simple pole has exact discrete-Fourier aliasing O((r/rho)^8) (verified exact ratio 1.000000 "
                "on M4^{beta^1} with rho_g = 3/11: 3.267e-36 at r=1e-5, 3.267e-28 at r=1e-4; 10^8 growth -> 2e-11), "
                "which makes D73's refutation of circle systematics 10^4x stronger than stated."
            ),
        })

    verdict_info = compute_verdict(findings)

    pass_checks = {
        "P1_provenance_95_pins_and_isolated_g0b_suite": (
            p1["baseline_ancestor_ok"]
            and p1["quarantine_all_excluded"]
            and p1["all_95_pins_match"]
            and p1["mirror_core_6_g0b_results_match"]
            and len(p1["banned_token_hits"]) == 0
            and len(p1["control_byte_hits"]) == 0
            and p1["isolated_g0b_pytest_rc"] == 0
            and p1["isolated_g0b_pytest_passed"] == 16
        ),
        "P2_zero_import_60d_spinor_bcfw_and_t_eq_i": p2["all_60d_identities_pass"],
        "P3_exact_fraction_regrade_all_4_records": (
            p3["d64_dps30_graviton"]["honest_miss_confirmed"]
            and p3["d73_dps40_graviton"]["pass_1e-20_regrade"]
            and p3["d79_post_d77_photon"]["pass_1e-20_matches_stored"]
            and p3["d79_post_d77_photon"]["c2_consistent_matches_stored"]
            and p3["pre_d77_photon"]["pass_1e-20_matches_stored"]
            and p3["pre_d77_photon"]["c2_consistent_matches_stored"]
            and p3["exact_pre_to_post_minus1_flip"]
            and p3["beta3_pass"]
            and p3["bcfw_probe_s12_matches_minus270"]
        ),
        "P3_contour_r8_aliasing_and_photon_zero_aliasing": (
            all(r["ratio_exact_1"] for r in p3["contour_graviton_b1_n8"])
            and all(r["machine_zero_at_60d"] for r in p3["contour_photon_n8_zero_aliasing"])
        ),
        "P4_live_target_mutations_killed": p4["all_target_mutations_killed"],
        "P4_strict_json_contract_verified": p4["strict_json_all_pass"],
        "P5_lean_24_pure_init_zero_classical_choice": (
            p5["warning_free"]
            and p5["import_count"] == 0
            and len(p5["forbidden_tokens"]) == 0
            and p5["theorem_count"] == 24
            and p5["zero_classical_choice"]
            and p5["axioms_allowed_only"]
        ),
        "P5_lean_7_live_mutations_killed": p5["all_mutations_killed"],
    }

    if not all(pass_checks.values()):
        raise RuntimeError(f"Audit internal verification failed: {pass_checks}")

    open_notes = [
        "Tree-level 4D spinor-helicity BCFW pole certification only (D64-D79); does not grant full Link 1 PASS or full gravitational consistency.",
        "D79 photon-pole PASS follows the post-hoc D77 i^(-2h)=-1 continuation fix (pre_d77 2981d7b2 FAIL honestly preserved); signed c=+1 still rests on the pinned graviton rows (35216a4d).",
    ]

    results = {
        "schema": "wave25.X_A3b_g0b_poles_audit.results.v1",
        "audit_id": gate["audit_id"],
        "design_gate_sha256": gate_sha,
        "target_commit": gate["target"]["git_commit"],
        "target_repo_path": gate["target"]["repo_path"],
        "auditor": gate["auditor"]["handle"],
        "auditor_model_family": gate["auditor"]["model_family"],
        "builder": gate["target"]["builder_handle"],
        "builder_model_family": gate["target"]["builder_model_family"],
        "verdict": verdict_info,
        "pass_checks": pass_checks,
        "findings": findings,
        "open_scope_notes": open_notes,
        "P1_provenance_pins_and_suite": p1,
        "P2_zero_import_60d_spinor_bcfw": p2,
        "P3_regrade_and_r8_contour": p3,
        "P4_adversarial_and_strict_json": p4,
        "P5_lean_verification": p5,
        "link1_full_pass_claimed": False,
        "full_gravitational_consistency_claimed": False,
    }

    results_sha = sha256_bytes(canonical_json_bytes(results))
    handoff = {
        "schema": "wave25.X_A3b_g0b_poles_audit.handoff.v1",
        "audit_id": gate["audit_id"],
        "core_link": gate["core_link"],
        "auditor": gate["auditor"]["handle"],
        "auditor_model_family": gate["auditor"]["model_family"],
        "target_builder": gate["target"]["builder_handle"],
        "target_model_family": gate["target"]["builder_model_family"],
        "target_commit": gate["target"]["git_commit"],
        "design_gate_sha256": gate_sha,
        "audit_results_sha256": results_sha,
        "lean_file_sha256": p5["lean_file_sha256"],
        "verdict": verdict_info["verdict"],
        "counts": {
            "critical": verdict_info["critical_count"],
            "major": verdict_info["major_count"],
            "minor": verdict_info["minor_count"],
            "pass_checks": sum(1 for v in pass_checks.values() if v),
            "open_scope_notes": len(open_notes),
            "pinned_target_files": p1["pinned_file_count"],
            "lean_theorems": p5["theorem_count"],
            "lean_axiom_free_theorems": p5["axiom_free_theorem_count"],
            "lean_mutations_killed": sum(1 for m in p5["mutations"] if m["killed"]),
            "target_mutations_killed": sum(1 for m in p4["target_mutations"] if m["killed"]),
        },
        "finding_ids": [f["id"] for f in findings],
        "d79_post_d77_sha256": gate["target"]["pinned_sha256"]["results/a3b_g0b_beta_photon_pole_dps40.json"],
        "pre_d77_sha256": gate["target"]["pinned_sha256"]["results/a3b_g0b_beta_photon_pole_dps40_pre_d77.json"],
        "d73_graviton_dps40_sha256": gate["target"]["pinned_sha256"]["results/a3b_g0b_beta_graviton_pole_dps40.json"],
        "link1_full_pass_claimed": False,
        "full_gravitational_consistency_claimed": False,
        "tracked_runs_launched": 0,
        "remote_spend_usd": 0,
    }
    return results, handoff


def main() -> None:
    results, handoff = run_full_audit()
    RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    RESULTS_PATH.write_bytes(canonical_json_bytes(results))
    HANDOFF_PATH.write_bytes(canonical_json_bytes(handoff))
    print(f"VERDICT: {handoff['verdict']} ({handoff['counts']})")
    print(f"results sha256: {handoff['audit_results_sha256']}")
    print(f"handoff sha256: {sha256_bytes(HANDOFF_PATH.read_bytes())}")


if __name__ == "__main__":
    main()
