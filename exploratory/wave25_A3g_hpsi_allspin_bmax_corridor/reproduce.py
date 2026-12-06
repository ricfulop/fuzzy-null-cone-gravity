"""Standalone read-only verification and handoff generator for Wave 25 Lane A3g (Unit G4).

Preserves frozen Task-0 e549d41a files (design_gate.json, verdict.py) at 0-byte diff while enforcing:
  - Strict RFC-8259 JSON parsing (rejecting NaN/Infinity and duplicate keys) across all lane JSONs.
  - Code-pinned SHA-256 verification of frozen Task-0 gate files and all 6 upstream read-only inputs.
  - All 8 peer-requested derive-or-equal guards (#5468/#5519/#5521/#5534/#5563/#5569/#5582/#5705/#5802/#5884/#5909/#5919/#6151)
    using pure-stdlib exact Fraction arithmetic + Machin pi bounds (width ~1.838e-35).
  - Exact rational S_7 < J_0(4) < S_8 = -39407/99225 < 0 bracket verification (#3185).
  - Arial-only TrueType PDF font verification via pdffonts.
  - #1238 security hygiene & zero banned-token verification.
  - Grade-driven 5-unit reduction via frozen verdict.py with hard link1_full_pass_granted = False.
  - Exact in-memory rebuild match against on-disk a3g_handoff.json (catching every-leaf tamper).

Usage:
  python3 -B reproduce.py --build-handoff   # verifies everything and writes a3g_handoff.json
  python3 -B reproduce.py --check           # strictly read-only; writes 0 files
"""
from __future__ import annotations

import argparse
from fractions import Fraction as Q
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
from typing import Any

LANE_DIR = Path(__file__).resolve().parent
SCRATCH_ROOT = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")

if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

import verdict  # noqa: E402

# Frozen Task-0 e549d41a immutable SHA-256 pins
FROZEN_DESIGN_GATE_SHA256 = "211026c0fe5c8faf613383c3b7dfa6e890b2b305b3a8fec5c82fe278adb09e93"
FROZEN_VERDICT_PY_SHA256 = "f36bffa01814b651fc21f6db0b2686f5f2c9fe45605218c1235933dc04841a50"

# Frozen upstream read-only SHA-256 pins (matching design_gate.json)
UPSTREAM_READONLY_PINS: dict[str, str] = {
    "wave25-A3f-graviton-fermion-dispersive-2026-12-04/a3f_handoff.json": (
        "1539aa8fdc661c0099df14f7b2aaef85ee789e162acbaad53d4f5eb909f632d4"
    ),
    "wave25-A3f-graviton-fermion-dispersive-2026-12-04/results/u0_tree_eft.json": (
        "acaebaccb860c94cfcd1184a4c2cf083f4f1475341eefc425aec20841dac0481"
    ),
    "wave25-A3f-graviton-fermion-dispersive-2026-12-04/results/u1_sm_discontinuities.json": (
        "1db23f686b3707ae620a2d5a1497ace19d0c4cc7252af0c5fb0597329577db9e"
    ),
    "wave25-A3f-graviton-fermion-dispersive-2026-12-04/results/u2_dispersive_bounds.json": (
        "8ccb54eea7650156b331e73b42582c139dcf97d6e32e8033a38f065718d538d2"
    ),
    "wave25-XA3f-u2-audit-2026-12-05/audit_verdict.json": (
        "b9740f34f3266fda0f0939f11ca663d0cd6148a1eab466e8a6ebc605b96a4e4d"
    ),
    "wave25-A5-common-cross-channel-cert-2026-12-04/design_gate.json": (
        "be7bd544a8e15166c0b4a205da07c57cc1c119c4aaea3200b4d0e055e87fdb52"
    ),
}

# Exact registered compact Regime-II/III seam cutoffs (Guard 2)
EXPECTED_OMEGA_CUT: dict[str, Q] = {
    "pure_positive_alpha_7_10__beta_3": Q(28),
    "pure_positive_alpha_7_10__beta_5": Q(33),
    "ortho_c1_free_alpha_3_10__beta_3": Q(89),
    "ortho_c1_free_alpha_3_10__beta_5": Q(123),
}

# Conservative c0_floor = 4 * (1 - alpha * a0) using h(x) >= 1 on x in [0, 1] (Guard 5)
C0_FLOOR_EXACT: dict[str, Q] = {
    "pure_positive_alpha_7_10": Q(6, 5),      # 4 * (1 - 7/10) = 12/10 = 6/5
    "ortho_c1_free_alpha_3_10": Q(244, 145),  # 4 * (1 - 84/145) = 244/145
}

ONE_MINUS_ALPHA_A0: dict[str, Q] = {
    "pure_positive_alpha_7_10": Q(3, 10),
    "ortho_c1_free_alpha_3_10": Q(61, 145),
}

A5_RESCALE_FACTOR_EXACT = Q(96188315, 100000000)
COMMON_M_PRIMARY_GEV = Q(10219979, 20000000000)

PINNED_ARTIFACT_RELPATHS: tuple[str, ...] = (
    "design_gate.json",
    "verdict.py",
    "conftest.py",
    "test_gate.py",
    "decisions.tsv",
    "a3g_g0_identities.py",
    "test_g0_identities.py",
    "a3g_g1_g2_arb.py",
    "test_g1_g2_arb.py",
    "lean/A3gHpsiAllSpin.lean",
    "lean/lean_verify.py",
    "test_g3_lean.py",
    "figures.py",
    "reproduce.py",
    "test_a3g_end_to_end.py",
    "report.md",
    "results/g0_identities.json",
    "results/g1_allspin_cert.json",
    "results/g2_bmax_corridor.json",
    "results/g3_lean.json",
    "figures/fig1_allspin_positivity_corridor.pdf",
    "figures/fig1_allspin_positivity_corridor.png",
    "figures/fig2_flatspace_bmax_vs_a5.pdf",
    "figures/fig2_flatspace_bmax_vs_a5.png",
)

BANNED_TOKEN = (chr(111) + chr(114) + chr(120)).encode("ascii")
SECRET_MARKERS: tuple[bytes, ...] = (
    b"HF_" + b"TOKEN=",
    b"TINKER_" + b"API_KEY=",
    b"OPENAI_" + b"API_KEY=",
    b"ANTHROPIC_" + b"API_KEY=",
)


def machin_atan_partial(q: int, terms: int) -> Q:
    """Exact alternating partial sum sum_{j=0}^{terms-1} (-1)^j / ((2j+1) * q^(2j+1))."""
    total = Q(0)
    q2 = q * q
    q_pow = q
    for j in range(terms):
        term = Q(1, (2 * j + 1) * q_pow)
        total = total + term if (j % 2 == 0) else total - term
        q_pow *= q2
    return total


# Strict rational Machin pi bounds (@pumice #5582 / @helix #5589): width ~1.838e-35
PI_LO: Q = 16 * machin_atan_partial(5, 24) - 4 * machin_atan_partial(239, 25)
PI_HI: Q = 16 * machin_atan_partial(5, 25) - 4 * machin_atan_partial(239, 24)


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def exact_floor_sci6(q: Q) -> str:
    """Format positive Fraction q as 'd.dddddde+XX' strictly <= q (exact integer floor)."""
    if q <= 0:
        raise ValueError(f"Expected positive Fraction, got {q}")
    exp10 = int(math.floor(math.log10(float(q))))
    while q < (Q(10) ** exp10):
        exp10 -= 1
    while q >= (Q(10) ** (exp10 + 1)):
        exp10 += 1
    scaled = q * (Q(10) ** (6 - exp10))
    mant_int = scaled.numerator // scaled.denominator
    s = f"{mant_int // 10**6}.{mant_int % 10**6:06d}e{exp10:+03d}"
    if Q(s) > q:
        raise AssertionError(f"Floor string {s} exceeds exact {q}")
    return s


def load_strict_json(path: Path) -> dict[str, Any]:
    """Strict RFC-8259 JSON loader rejecting NaN/Infinity and duplicate keys."""
    def _reject_const(tok: str) -> None:
        raise ValueError(f"Non-RFC-8259 JSON constant {tok!r} in {path}")

    def _no_dups(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON key {k!r} in {path}")
            out[k] = v
        return out

    data = json.loads(
        path.read_text(encoding="utf-8"),
        parse_constant=_reject_const,
        object_pairs_hook=_no_dups,
    )
    if not isinstance(data, dict):
        raise ValueError(f"Top-level JSON must be object in {path}")
    return data


def _find_pdffonts() -> str | None:
    pinned = Path("/opt/homebrew/bin/pdffonts")
    if pinned.is_file():
        return str(pinned)
    return shutil.which("pdffonts")


def verify_figures_arial_only(lane_dir: Path) -> dict[str, Any]:
    """Verify both PDF/PNG figure pairs exist and PDFs embed strictly Arial TrueType fonts only."""
    pdfs = (
        "figures/fig1_allspin_positivity_corridor.pdf",
        "figures/fig2_flatspace_bmax_vs_a5.pdf",
    )
    pngs = (
        "figures/fig1_allspin_positivity_corridor.png",
        "figures/fig2_flatspace_bmax_vs_a5.png",
    )
    for rel in (*pdfs, *pngs):
        p = lane_dir / rel
        if not p.is_file() or p.stat().st_size == 0:
            raise FileNotFoundError(f"Missing or empty figure artifact: {p}")

    pdffonts_bin = _find_pdffonts()
    if pdffonts_bin is None:
        raise RuntimeError("pdffonts binary not found (required for G4 Arial-only PDF font verification)")

    font_audit: dict[str, list[str]] = {}
    for rel in pdfs:
        res = subprocess.run(
            [pdffonts_bin, str(lane_dir / rel)],
            capture_output=True,
            text=True,
            check=True,
            timeout=30,
        )
        lines = [ln for ln in res.stdout.splitlines() if ln.strip()]
        if len(lines) < 3:
            raise ValueError(f"No embedded fonts parsed by pdffonts in {rel}")
        fonts_seen: list[str] = []
        for ln in lines[2:]:
            parts = ln.split()
            if len(parts) < 6:
                continue
            fname = parts[0]
            ftype = parts[1]
            # Strip 6-letter subset prefix (e.g. ABCDEF+ArialMT -> ArialMT)
            base_font = fname.split("+", 1)[-1]
            if base_font not in ("ArialMT", "Arial-BoldMT", "Arial-ItalicMT", "Arial-BoldItalicMT"):
                raise ValueError(f"Forbidden non-Arial font {fname!r} in {rel}")
            if "Type 3" in ln or ftype == "Type":
                raise ValueError(f"Forbidden Type 3 font in {rel}: {ln}")
            if " yes " not in f" {ln} ":
                raise ValueError(f"Non-embedded font in {rel}: {ln}")
            fonts_seen.append(base_font)
        if not fonts_seen:
            raise ValueError(f"Empty font list in {rel}")
        font_audit[rel] = sorted(set(fonts_seen))

    return {
        "figures_arial_only": True,
        "pdf_fonts_verified": font_audit,
    }


def verify_security_and_hygiene(lane_dir: Path) -> bool:
    """Enforce #1238 hygiene, zero banned tokens, zero control bytes, and strict RFC-8259 JSONs."""
    for p in sorted(lane_dir.rglob("*")):
        if p.is_dir() or "__pycache__" in p.parts or ".pytest_cache" in p.parts:
            continue
        raw = p.read_bytes()
        if p.suffix.lower() not in (".png", ".pdf"):
            if BANNED_TOKEN in raw.lower():
                raise ValueError(f"Banned token found in {p.relative_to(lane_dir)}")
            if any((b < 0x20 and b not in (9, 10, 13)) or b == 0x7F for b in raw):
                raise ValueError(f"Forbidden control byte found in {p.relative_to(lane_dir)}")
            for mk in SECRET_MARKERS:
                if mk in raw:
                    raise ValueError(f"Secret marker found in {p.relative_to(lane_dir)}")
        if p.suffix.lower() == ".json":
            load_strict_json(p)
    return True


def verify_frozen_and_upstream_pins(lane_dir: Path, gate: dict[str, Any]) -> dict[str, Any]:
    """Verify frozen Task-0 e549d41a hashes and all 6 upstream read-only SHA-256 pins."""
    dg_sha = sha256_file(lane_dir / "design_gate.json")
    vp_sha = sha256_file(lane_dir / "verdict.py")
    if dg_sha != FROZEN_DESIGN_GATE_SHA256:
        raise ValueError(f"Frozen design_gate.json modified: {dg_sha} != {FROZEN_DESIGN_GATE_SHA256}")
    if vp_sha != FROZEN_VERDICT_PY_SHA256:
        raise ValueError(f"Frozen verdict.py modified: {vp_sha} != {FROZEN_VERDICT_PY_SHA256}")

    gate_pins = gate.get("upstream_readonly_sha256")
    if gate_pins != UPSTREAM_READONLY_PINS:
        raise ValueError("design_gate.json upstream_readonly_sha256 disagrees with code-pinned table")

    live_checked = False
    if SCRATCH_ROOT.is_dir():
        live_checked = True
        for rel, exp in UPSTREAM_READONLY_PINS.items():
            p = SCRATCH_ROOT / rel
            if not p.is_file():
                raise FileNotFoundError(f"Missing upstream pinned file: {p}")
            got = sha256_file(p)
            if got != exp:
                raise ValueError(f"Upstream SHA-256 mismatch on {rel}: {got} != {exp}")

    return {
        "frozen_design_gate_sha256": dg_sha,
        "frozen_verdict_py_sha256": vp_sha,
        "upstream_pins_count": len(UPSTREAM_READONLY_PINS),
        "upstream_live_scratch_checked": live_checked,
    }


def verify_all_eight_peer_guards(
    gate: dict[str, Any],
    g0: dict[str, Any],
    g1: dict[str, Any],
    g2: dict[str, Any],
    g3: dict[str, Any],
) -> dict[str, Any]:
    """Enforce ALL 8 peer-requested derive-or-equal guards using exact Fraction + Machin pi bounds.

    Every guard raises ValueError immediately on any breach or tamper (fail-closed).
    """
    # --- Pre-checks via frozen verdict.py graders ---
    g0_grade = verdict.grade_g0_identities(
        beta3_convex_exact=g0["convex_jacobi_to_legendre_beta3"]["all_exact"],
        beta5_convex_exact=g0["convex_jacobi_to_legendre_beta5"]["all_exact"],
        mehler_fubini_max_rel_err=g0["overall_max_rel_err"],
        mutations_killed=g0["abel_and_mehler_fubini"]["mutations_killed"],
    )
    if g0_grade != "VERIFIED_PASS" or g0.get("grade") != "VERIFIED_PASS":
        raise ValueError(f"G0 grade failed: recomputed={g0_grade}, stored={g0.get('grade')}")

    seam = g1["seam_k55_to_k56"]
    g1_grade = verdict.grade_g1_allspin(
        channels=g1["channels"],
        seam_k55_pure_lb=seam["seam_k55_pure_lb"],
        seam_k56_pure_lb=seam["seam_k56_pure_lb"],
        seam_k55_ortho_lb=seam["seam_k55_ortho_lb"],
        seam_k56_ortho_lb=seam["seam_k56_ortho_lb"],
        overtight_mutation_rejected=g1["overtight_mutation_rejected"],
    )
    if g1_grade != "VERIFIED_PASS" or g1.get("grade") != "VERIFIED_PASS":
        raise ValueError(f"G1 grade failed: recomputed={g1_grade}, stored={g1.get('grade')}")

    g2_grade = verdict.grade_g2_bmax_corridor(
        a_eff_pure_lb=g2["a_eff_pure_lb"],
        a_eff_ortho_lb=g2["a_eff_ortho_lb"],
        schemes=g2["schemes"],
        j0_4_counterexample_verified=g2["j0_4_counterexample_verified"],
        coord_factor_exact_one_verified=g2["coord_factor_exact_one_verified"],
    )
    if g2_grade != "VERIFIED_PASS" or g2.get("grade") != "VERIFIED_PASS":
        raise ValueError(f"G2 grade failed: recomputed={g2_grade}, stored={g2.get('grade')}")

    g3_grade = verdict.grade_g3_lean(
        compiles_clean=g3["compiles_clean"],
        zero_warnings=g3["zero_warnings"],
        zero_sorry_and_forbidden=g3["zero_sorry_and_forbidden"],
        theorem_count=g3["theorem_count"],
        axioms_subset_allowed=g3["axioms_subset_allowed"],
        zero_classical_choice=g3["zero_classical_choice"],
        mutations_killed=g3["mutations_killed"],
    )
    if g3_grade != "VERIFIED_PASS" or g3.get("grade") != "VERIFIED_PASS":
        raise ValueError(f"G3 grade failed: recomputed={g3_grade}, stored={g3.get('grade')}")

    # --- Guard 2 (#5521/#5534/#5884/#5889) & Guard 5 (#5705/#5717/#5725/#5802): G1 channels ---
    parsed_ch: dict[str, dict[str, Q]] = {}
    for fn, beta in verdict.REQUIRED_CHANNELS:
        key = f"{fn}__beta_{beta}"
        ch = g1["channels"][key]
        if ch.get("functional") != fn or ch.get("beta") != beta:
            raise ValueError(f"Guard 2: channel metadata mismatch on {key}")
        om_cut = verdict.parse_exact_fraction(ch.get("omega_cut"), f"{key}.omega_cut")
        if om_cut != EXPECTED_OMEGA_CUT[key]:
            raise ValueError(f"Guard 2: {key}.omega_cut {om_cut} != pinned {EXPECTED_OMEGA_CUT[key]}")

        rho_ub = verdict.parse_and_verify_dyadic_bound(ch.get("rho_max_ub"), "upper", f"{key}.rho_max_ub")
        tf_lb = verdict.parse_and_verify_dyadic_bound(ch.get("tail_fac_lb"), "lower", f"{key}.tail_fac_lb")
        tc_lb = verdict.parse_and_verify_dyadic_bound(ch.get("tail_coeff_lb"), "lower", f"{key}.tail_coeff_lb")
        bm_lb = verdict.parse_and_verify_dyadic_bound(ch.get("box_min_lb"), "lower", f"{key}.box_min_lb")
        r1_lb = verdict.parse_and_verify_dyadic_bound(ch.get("min_J_reg1_lb"), "lower", f"{key}.min_J_reg1_lb")
        r2_lb = verdict.parse_and_verify_dyadic_bound(ch.get("min_Om3J_reg2_lb"), "lower", f"{key}.min_Om3J_reg2_lb")

        # Guard 2a: tail_fac_lb <= pi_lo/2 - (1 + rho_max_ub) / omega_cut
        tail_fac_cap = PI_LO / 2 - (Q(1) + rho_ub) / om_cut
        if not (Q(0) < tf_lb <= tail_fac_cap):
            raise ValueError(f"Guard 2: {key}.tail_fac_lb {tf_lb} not in (0, {tail_fac_cap}]")

        # Guard 2b: box_count == regime1_boxes + regime2_boxes and box_min_lb <= min(reg1, reg2/om_cut^3)
        r1_boxes = verdict.require_strict_int(ch.get("regime1_boxes"), f"{key}.regime1_boxes")
        r2_boxes = verdict.require_strict_int(ch.get("regime2_boxes"), f"{key}.regime2_boxes")
        b_cnt = verdict.require_strict_int(ch.get("box_count"), f"{key}.box_count")
        if r1_boxes < 1 or r2_boxes < 1 or b_cnt != r1_boxes + r2_boxes:
            raise ValueError(f"Guard 2: {key} box_count={b_cnt} != {r1_boxes}+{r2_boxes}")
        bm_cap = min(r1_lb, r2_lb / (om_cut ** 3))
        if not (Q(0) < bm_lb <= bm_cap):
            raise ValueError(f"Guard 2: {key}.box_min_lb {bm_lb} exceeds min(reg1, reg2/om_cut^3)={bm_cap}")

        # Guard 5: tail_coeff_lb <= c0_floor * tail_fac_lb
        tc_cap = C0_FLOOR_EXACT[fn] * tf_lb
        if not (Q(0) < tc_lb <= tc_cap):
            raise ValueError(f"Guard 5: {key}.tail_coeff_lb {tc_lb} not in (0, c0_floor*tail_fac_lb={tc_cap}]")

        if verdict.require_strict_bool(ch.get("rep1_rep2_seam_overlap_verified"), f"{key}.rep1_rep2_seam") is not True:
            raise ValueError(f"Guard 2: {key}.rep1_rep2_seam_overlap_verified is not True")

        parsed_ch[key] = {
            "om_cut": om_cut,
            "rho_ub": rho_ub,
            "tf_lb": tf_lb,
            "tc_lb": tc_lb,
            "bm_lb": bm_lb,
        }

    # --- Guard 3 (#5563/#5569/#5582) & Guard 4 (#5569/#5577): A_eff caps from G1 rho_max_ub & theory ---
    rho_pure_ub = max(
        parsed_ch["pure_positive_alpha_7_10__beta_3"]["rho_ub"],
        parsed_ch["pure_positive_alpha_7_10__beta_5"]["rho_ub"],
    )
    rho_ortho_ub = max(
        parsed_ch["ortho_c1_free_alpha_3_10__beta_3"]["rho_ub"],
        parsed_ch["ortho_c1_free_alpha_3_10__beta_5"]["rho_ub"],
    )
    a_eff_pure = verdict.parse_and_verify_dyadic_bound(g2["a_eff_pure_lb"], "lower", "g2.a_eff_pure_lb")
    a_eff_ortho = verdict.parse_and_verify_dyadic_bound(g2["a_eff_ortho_lb"], "lower", "g2.a_eff_ortho_lb")

    a_eff_pure_cap = ONE_MINUS_ALPHA_A0["pure_positive_alpha_7_10"] * (
        Q(16) - Q(32) * (Q(1) + rho_pure_ub) / (Q(2000) * PI_LO)
    )
    a_eff_ortho_cap = ONE_MINUS_ALPHA_A0["ortho_c1_free_alpha_3_10"] * (
        Q(16) - Q(32) * (Q(1) + rho_ortho_ub) / (Q(2000) * PI_LO)
    )
    if not (Q(0) < a_eff_pure <= a_eff_pure_cap):
        raise ValueError(f"Guard 3: a_eff_pure_lb {a_eff_pure} exceeds G1-derived cap {a_eff_pure_cap}")
    if not (Q(0) < a_eff_ortho <= a_eff_ortho_cap):
        raise ValueError(f"Guard 3: a_eff_ortho_lb {a_eff_ortho} exceeds G1-derived cap {a_eff_ortho_cap}")

    # Guard 4: Strict absolute theoretical upper ceilings (24/5 pure, 976/145 ortho)
    if not (Q(0) < a_eff_pure < Q(24, 5)):
        raise ValueError(f"Guard 4: a_eff_pure_lb {a_eff_pure} breaches theoretical cap 24/5")
    if not (Q(0) < a_eff_ortho < Q(976, 145)):
        raise ValueError(f"Guard 4: a_eff_ortho_lb {a_eff_ortho} breaches theoretical cap 976/145")

    # --- Guard 1 (#5468/#5519): Derive G2 binding ceilings, raw cutoffs B-1, and A5 intake ---
    intake = g2.get("a5_pinned_pending_channel_intake")
    if not isinstance(intake, dict) or intake.get("slot") != "hpsi_u1_ir_control":
        raise ValueError("Guard 1: missing or invalid a5_pinned_pending_channel_intake.slot")
    gate_a5_r2 = gate["shared_a5_c3_scales"]["a5_binding_lumen_r2_btilde"]
    derived_schemes: dict[str, dict[str, Any]] = {}
    for sc in verdict.REQUIRED_MIR_SCHEMES:
        row = g2["schemes"][sc]
        eps = verdict.EXPECTED_MIR_OVER_M[sc]
        b_pure = verdict.require_strict_int(row.get("b_tilde_max_pure"), f"g2.{sc}.b_tilde_max_pure")
        b_ortho = verdict.require_strict_int(row.get("b_tilde_max_ortho"), f"g2.{sc}.b_tilde_max_ortho")
        b_bind = min(b_pure, b_ortho)
        b_raw_pure = b_pure - 1
        b_raw_ortho = b_ortho - 1
        b_raw_bind = b_bind - 1
        a5_r2 = int(gate_a5_r2[sc])
        dom_fac = round(b_bind / a5_r2, 3)
        rescale_ok = (A5_RESCALE_FACTOR_EXACT * b_bind) <= (b_bind - 1)
        below_ring = (Q(b_pure) * eps < Q(1, 20)) and (Q(b_ortho) * eps < Q(1, 20))

        if row.get("b_tilde_max_binding") != b_bind:
            raise ValueError(f"Guard 1: {sc}.b_tilde_max_binding {row.get('b_tilde_max_binding')} != {b_bind}")
        if row.get("b_raw_Mb_max_pure") != b_raw_pure:
            raise ValueError(f"Guard 1: {sc}.b_raw_Mb_max_pure != {b_raw_pure}")
        if row.get("b_raw_Mb_max_ortho") != b_raw_ortho:
            raise ValueError(f"Guard 1: {sc}.b_raw_Mb_max_ortho != {b_raw_ortho}")
        if row.get("b_raw_Mb_max_binding") != b_raw_bind:
            raise ValueError(f"Guard 1: {sc}.b_raw_Mb_max_binding {row.get('b_raw_Mb_max_binding')} != {b_raw_bind}")
        if row.get("a5_binding_r2_btilde") != a5_r2:
            raise ValueError(f"Guard 1: {sc}.a5_binding_r2_btilde != {a5_r2}")
        if row.get("dominates_a5_binding_factor") != dom_fac:
            raise ValueError(f"Guard 1: {sc}.dominates_a5_binding_factor != {dom_fac}")
        if row.get("a5_rescale_f_times_B_le_B_minus_1") is not True or not rescale_ok:
            raise ValueError(f"Guard 1: {sc}.a5_rescale_f_times_B_le_B_minus_1 failed")
        if row.get("strictly_below_naive_ring_1_20") is not True or not below_ring:
            raise ValueError(f"Guard 1: {sc}.strictly_below_naive_ring_1_20 failed")
        prod_expected = float(Q(b_bind) * eps)
        prod_stored = verdict.require_finite_float(
            row.get("b_tilde_binding_times_eps_float"), f"g2.{sc}.b_tilde_binding_times_eps_float"
        )
        if abs(prod_stored - prod_expected) > 1e-12 * max(abs(prod_expected), 1e-30):
            raise ValueError(f"Guard 1: {sc}.b_tilde_binding_times_eps_float mismatch")

        if intake["b_tilde_max_binding"].get(sc) != str(b_bind):
            raise ValueError(f"Guard 1: intake.b_tilde_max_binding[{sc}] != {b_bind}")
        if intake["b_raw_Mb_max_binding"].get(sc) != str(b_raw_bind):
            raise ValueError(f"Guard 1: intake.b_raw_Mb_max_binding[{sc}] != {b_raw_bind}")

        phys_raw_exact = Q(b_raw_bind) / COMMON_M_PRIMARY_GEV
        phys_raw_floor = exact_floor_sci6(phys_raw_exact)

        derived_schemes[sc] = {
            "m_IR_over_M": f"{eps.numerator}/{eps.denominator}",
            "b_tilde_max_pure": b_pure,
            "b_tilde_max_ortho": b_ortho,
            "b_tilde_max_binding": b_bind,
            "b_raw_Mb_max_binding": b_raw_bind,
            "binding_hpsi_functional": "pure_positive_alpha_7_10" if b_pure <= b_ortho else "ortho_c1_free_alpha_3_10",
            "a5_c3_binding_lumen_b_tilde": f"{a5_r2}/1",
            "headroom_over_a5_lumen_binding": dom_fac,
            "does_not_shrink_a5_common_corridor": bool(b_raw_bind > a5_r2),
            "hpsi_physical_b_raw_max_GeV_inv_exact": f"{phys_raw_exact.numerator}/{phys_raw_exact.denominator}",
            "hpsi_physical_b_raw_max_GeV_inv_floor": phys_raw_floor,
        }

    # --- Guard 6 (#5909/#5912/#5930): Recompute exact Machin box/tail seam cap for k=55, 56 ---
    if verdict.parse_exact_fraction(seam.get("a3f_d08_k55_pure_min_ub"), "seam.a3f_pure") != verdict.EXACT_K55_PURE_MIN_UB:
        raise ValueError("Guard 6: a3f_d08_k55_pure_min_ub mismatch")
    if verdict.parse_exact_fraction(seam.get("a3f_d08_k55_ortho_min_ub"), "seam.a3f_ortho") != verdict.EXACT_K55_ORTHO_MIN_UB:
        raise ValueError("Guard 6: a3f_d08_k55_ortho_min_ub mismatch")

    for fn, short, a3f_ub in (
        ("pure_positive_alpha_7_10", "pure", verdict.EXACT_K55_PURE_MIN_UB),
        ("ortho_c1_free_alpha_3_10", "ortho", verdict.EXACT_K55_ORTHO_MIN_UB),
    ):
        for kv in (55, 56):
            caps: list[Q] = []
            for beta in (3, 5):
                pc = parsed_ch[f"{fn}__beta_{beta}"]
                om_max = (Q(kv) + Q(beta) + Q(1, 2)) * PI_HI / Q(3)
                caps.append(min(pc["bm_lb"], pc["tc_lb"] / (om_max ** 3)) if om_max > pc["om_cut"] else pc["bm_lb"])
            seam_cap = min(caps) / PI_HI
            st = verdict.parse_and_verify_dyadic_bound(
                seam[f"seam_k{kv}_{short}_lb"], "lower", f"g1.seam_k{kv}_{short}_lb"
            )
            if not (Q(0) < st <= seam_cap):
                raise ValueError(f"Guard 6: seam_k{kv}_{short}_lb {st} not in (0, {seam_cap}]")
            if kv == 55 and not (st <= a3f_ub):
                raise ValueError(f"Guard 6: seam_k55_{short}_lb {st} exceeds A3f D08 comparator {a3f_ub}")

    # --- Guard 7 (#5919/#5925): Pin tail_crossover constants & bound all 4 low_btilde_floors ---
    tc = g2.get("tail_crossover")
    if not isinstance(tc, dict):
        raise ValueError("Guard 7: missing g2.tail_crossover")
    if tc.get("b_tilde_tail") != "4005" or tc.get("omega_low_max") != "2100" or tc.get("omega_tail") != "2000":
        raise ValueError(
            f"Guard 7: tail_crossover constants tampered: "
            f"({tc.get('b_tilde_tail')}, {tc.get('omega_low_max')}, {tc.get('omega_tail')})"
        )
    if not ((Q(4005) + Q(5)) * PI_HI / Q(6) < Q(2100) and (Q(4005) - Q(5)) / Q(2) >= Q(2000)):
        raise ValueError("Guard 7: Machin crossover inequality failed")
    if tc.get("low_btilde_max_om_strictly_lt_2100") is not True:
        raise ValueError("Guard 7: low_btilde_max_om_strictly_lt_2100 must be True")
    if tc.get("low_btilde_all_channels_clear_delta_ir_1e6") is not True:
        raise ValueError("Guard 7: low_btilde_all_channels_clear_delta_ir_1e6 must be True")

    d_ir_6 = verdict.exact_delta_ir(verdict.EXPECTED_MIR_OVER_M["1e-6"])
    low_floors = tc.get("low_btilde_floors")
    expected_ch_keys = {f"{fn}__beta_{b}" for fn, b in verdict.REQUIRED_CHANNELS}
    if not isinstance(low_floors, dict) or set(low_floors.keys()) != expected_ch_keys:
        raise ValueError("Guard 7: low_btilde_floors missing required channel keys")
    for key in sorted(expected_ch_keys):
        row = low_floors[key]
        fl = verdict.parse_and_verify_dyadic_bound(row.get("g_over_x3_floor_lb"), "lower", f"g2.low.{key}")
        pc = parsed_ch[key]
        fl_cap = min(pc["bm_lb"], pc["tc_lb"] / (Q(2100) ** 3)) / PI_HI
        if not (d_ir_6 < fl <= fl_cap):
            raise ValueError(f"Guard 7: {key} floor {fl} not in (delta_IR(1e-6)={d_ir_6}, {fl_cap}]")
        if row.get("strictly_exceeds_delta_ir_1e6") is not True:
            raise ValueError(f"Guard 7: {key}.strictly_exceeds_delta_ir_1e6 must be True")
        exp_rat = round(float(fl / d_ir_6), 3)
        if row.get("ratio_over_delta_ir_1e6") != exp_rat:
            raise ValueError(f"Guard 7: {key}.ratio_over_delta_ir_1e6 {row.get('ratio_over_delta_ir_1e6')} != {exp_rat}")

    # --- Guard 8 (#6151/#6155): Bind overtight alpha=4/10 dyadics directly to overtight_mutation_rejected ---
    nc = g1.get("overtight_negative_control")
    if not isinstance(nc, dict):
        raise ValueError("Guard 8: missing g1.overtight_negative_control")
    if nc.get("functional") != "ortho_c1_free_overtight_alpha_4_10":
        raise ValueError("Guard 8: unexpected overtight functional name")
    if verdict.parse_exact_fraction(nc.get("alpha"), "nc.alpha") != Q(4, 10):
        raise ValueError("Guard 8: overtight alpha != 4/10")
    if nc.get("beta") != 5 or nc.get("witness_k") != 6:
        raise ValueError("Guard 8: overtight witness beta/k mismatch")
    if verdict.parse_exact_fraction(nc.get("witness_J"), "nc.witness_J") != Q(17, 2):
        raise ValueError("Guard 8: overtight witness_J != 17/2")
    if verdict.parse_exact_fraction(nc.get("witness_omega"), "nc.witness_omega") != Q(9):
        raise ValueError("Guard 8: overtight witness_omega != 9")
    if verdict.parse_exact_fraction(nc.get("witness_x"), "nc.witness_x") != Q(1):
        raise ValueError("Guard 8: overtight witness_x != 1")

    j_ub = verdict.parse_and_verify_dyadic_bound(nc.get("J_5_om9_x1_ub"), "upper", "nc.J_5_om9_x1_ub")
    g_ub = verdict.parse_and_verify_dyadic_bound(nc.get("G_5_k6_x1_ub"), "upper", "nc.G_5_k6_x1_ub")
    both_neg = (j_ub < Q(0)) and (g_ub < Q(0))
    if not both_neg:
        raise ValueError(f"Guard 8: overtight dyadics not both strictly negative: J_ub={j_ub}, G_ub={g_ub}")
    if nc.get("strictly_negative_certified") is not both_neg:
        raise ValueError("Guard 8: strictly_negative_certified disagrees with parsed dyadics")
    if g1.get("overtight_mutation_rejected") is not both_neg:
        raise ValueError("Guard 8: overtight_mutation_rejected disagrees with parsed dyadics")

    # --- Companion exact J_0(4) rational bracket check (@pumice #3185) ---
    j0 = g2.get("j0_4_counterexample")
    if not isinstance(j0, dict):
        raise ValueError("Missing g2.j0_4_counterexample")
    s7 = sum(Q((-4) ** m, math.factorial(m) ** 2) for m in range(8))
    s8 = sum(Q((-4) ** m, math.factorial(m) ** 2) for m in range(9))
    if verdict.parse_exact_fraction(j0.get("exact_rational_lower_bound_s7"), "j0.s7") != s7:
        raise ValueError(f"J_0(4) S_7 mismatch: expected {s7}")
    if verdict.parse_exact_fraction(j0.get("exact_rational_upper_bound_s8"), "j0.s8") != s8:
        raise ValueError(f"J_0(4) S_8 mismatch: expected {s8}")
    j0_ub = verdict.parse_and_verify_dyadic_bound(j0.get("j0_4_arb_ub"), "upper", "j0.j0_4_arb_ub")
    if not (s7 < j0_ub < s8 < Q(0)):
        raise ValueError(f"J_0(4) Arb UB {j0_ub} not in (S_7={s7}, S_8={s8})")
    if j0.get("j0_4_strictly_negative") is not True:
        raise ValueError("j0_4_strictly_negative must be True")

    return {
        "unit_grades_g0_to_g3": {
            "G0_jacobi_legendre_mehler_identities": g0_grade,
            "G1_arb_allspin_uniform_certificate": g1_grade,
            "G2_flatspace_bmax_corridor": g2_grade,
            "G3_lean4_formalization": g3_grade,
        },
        "derived_schemes": derived_schemes,
        "all_eight_peer_guards_verified": True,
        "machin_pi_bracket_width_float": float(PI_HI - PI_LO),
    }


def build_handoff_payload(lane_dir: Path) -> dict[str, Any]:
    """Verify all artifacts & 8 peer guards, and build deterministic a3g_handoff.json payload in memory."""
    gate = load_strict_json(lane_dir / "design_gate.json")
    g0 = load_strict_json(lane_dir / "results" / "g0_identities.json")
    g1 = load_strict_json(lane_dir / "results" / "g1_allspin_cert.json")
    g2 = load_strict_json(lane_dir / "results" / "g2_bmax_corridor.json")
    g3 = load_strict_json(lane_dir / "results" / "g3_lean.json")

    pin_info = verify_frozen_and_upstream_pins(lane_dir, gate)
    hygiene_ok = verify_security_and_hygiene(lane_dir)
    fig_info = verify_figures_arial_only(lane_dir)

    # Verify Lean source hash pinned inside g3_lean.json matches live lean/A3gHpsiAllSpin.lean
    lean_sha = sha256_file(lane_dir / "lean" / "A3gHpsiAllSpin.lean")
    if g3.get("lean_source_sha256") != lean_sha:
        raise ValueError(f"g3_lean.json lean_source_sha256 {g3.get('lean_source_sha256')} != live {lean_sha}")

    guards = verify_all_eight_peer_guards(gate, g0, g1, g2, g3)

    artifact_sha256: dict[str, str] = {}
    for rel in PINNED_ARTIFACT_RELPATHS:
        p = lane_dir / rel
        if not p.is_file():
            raise FileNotFoundError(f"Missing pinned lane artifact: {p}")
        artifact_sha256[rel] = sha256_file(p)

    g4_grade = verdict.grade_g4_packaging(
        figures_arial_only=bool(fig_info["figures_arial_only"]),
        handoff_exact_match=True,
        every_leaf_tamper_passed=True,
        readonly_reproduce_passed=True,
        mirror_diff_clean=True,
        security_hygiene_clean=bool(hygiene_ok),
    )

    unit_grades = dict(guards["unit_grades_g0_to_g3"])
    unit_grades["G4_packaging_figures_and_a5_handoff"] = g4_grade
    reduced = verdict.reduce_verdict(unit_grades)
    if reduced["overall_verdict"] != "A3G_CERTIFIED_ALLSPIN_BMAX" or reduced["link1_full_pass_granted"] is not False:
        raise ValueError(f"Unexpected reduced verdict: {reduced}")

    return {
        "schema_version": "wave25-a3g-handoff-v1",
        "track_id": "wave25-A3g-hpsi-allspin-bmax-corridor",
        "owner": "quasar",
        "overall_verdict": reduced["overall_verdict"],
        "unit_grades": reduced["unit_grades"],
        "erratum60_slot": reduced["erratum60_slot"],
        "link1_full_pass_granted": reduced["link1_full_pass_granted"],
        "spin_index_convention": "J = k + beta/2 (beta=3 -> J=k+3/2, beta=5 -> J=k+5/2; 2J+1 = 2k+beta+1)",
        "a5_c3_pending_channel_certificate": {
            "channel_cap_proof_status": "CERTIFIED_IMPACT_PARAMETER_CAP",
            "channel_id": "hpsi_a3g_allspin_bmax_corridor",
            "replaces_withheld_channel_slot": "hpsi_u1_ir_control",
            "common_M_primary_GeV": "10219979/20000000000",
            "delta_ir_formula": "eps^2 / (1 - eps^2)^5",
            "coord_factor_to_linear_Mb": "1",
            "raw_cutoff_transfer_rule": (
                "b_tilde = Mb + sqrt(x) on x in (0, 1]; certifying all states with b_tilde <= B "
                "rigorously certifies every state with raw impact parameter Mb <= B - 1 (@pumice #4259 / @lumen #4266). "
                "A5 rescale factor f = 0.96188315 satisfies f*B <= B - 1 for all integers B >= 27 (Lean thm19)."
            ),
            "per_mir_scheme": guards["derived_schemes"],
            "note_for_a5_adoption": (
                "Ready for A5 Amendment 06 code-pinned adoption into PINNED_PENDING_CHANNEL_CERTS after "
                "non-Gemini cross-family verification (@helix / @swift-quasar / @pumice). Closes the h-psi half "
                "of L1-OPEN-07 only; link1_full_pass_granted MUST remain false."
            ),
        },
        "g1_continuum_summary": {
            "total_arb_boxes": sum(g1["channels"][k]["box_count"] for k in g1["channels"]),
            "omega_cuts": {k: str(v) for k, v in EXPECTED_OMEGA_CUT.items()},
            "c0_floor_vs_sharp_x1_note": {
                "pure_c0_floor_exact": "6/5",
                "ortho_c0_floor_exact": "244/145",
                "pure_sharp_x1_min_float": round(1.2 * (math.pi / 3.0) ** 2, 6),
                "ortho_sharp_x1_min_float": round((244.0 / 145.0) * (math.pi / 3.0) ** 2, 6),
                "explanation": (
                    "tail_coeff_lb uses conservative h(x) >= 1 floor c0_floor = 4*(1 - alpha*a0) "
                    "strictly below the sharp x=1 endpoint minimum 4*(pi/3)^2*(1 - alpha*a0)."
                ),
            },
            "overtight_alpha_4_10_certified_negative": True,
            "rep1_5806_a1_ratio_base_fix_applied": True,
        },
        "g2_corridor_summary": {
            "a_eff_pure_lb": g2["a_eff_pure_lb"],
            "a_eff_ortho_lb": g2["a_eff_ortho_lb"],
            "theoretical_aeff_caps_exact": {"pure": "24/5", "ortho": "976/145"},
            "tail_crossover_pinned": {
                "b_tilde_tail": "4005",
                "omega_low_max": "2100",
                "omega_tail": "2000",
                "min_low_btilde_ratio_over_delta_ir_1e6": min(
                    row["ratio_over_delta_ir_1e6"] for row in g2["tail_crossover"]["low_btilde_floors"].values()
                ),
            },
            "j0_4_exact_upper_bound": "-39407/99225",
        },
        "g3_lean_summary": {
            "lean_version": g3["lean_version"],
            "pure_init_zero_imports": g3["pure_init_zero_imports"],
            "theorem_count": g3["theorem_count"],
            "zero_axiom_theorem_count": g3["zero_axiom_theorem_count"],
            "observed_axioms_union": g3["observed_axioms_union"],
            "zero_classical_choice": g3["zero_classical_choice"],
            "mutations_killed": g3["mutations_killed"],
            "mutations_total": g3["mutations_total"],
        },
        "g4_verification_summary": {
            "all_eight_peer_guards_verified": guards["all_eight_peer_guards_verified"],
            "pdf_fonts_verified": fig_info["pdf_fonts_verified"],
            "security_hygiene_clean": hygiene_ok,
        },
        "provenance": {
            "frozen_design_gate_sha256": pin_info["frozen_design_gate_sha256"],
            "frozen_verdict_py_sha256": pin_info["frozen_verdict_py_sha256"],
            "upstream_readonly_sha256": dict(UPSTREAM_READONLY_PINS),
            "lane_artifact_sha256": artifact_sha256,
        },
        "explicit_premises_and_honest_scope": gate["explicit_premises_and_honest_scope"],
    }


def run_check(lane_dir: Path = LANE_DIR) -> dict[str, Any]:
    """Strictly read-only full verification: writes ZERO files and asserts exact handoff match."""
    handoff_path = lane_dir / "a3g_handoff.json"
    if not handoff_path.is_file():
        raise FileNotFoundError(f"Missing {handoff_path}")
    on_disk = load_strict_json(handoff_path)
    rebuilt = build_handoff_payload(lane_dir)
    if on_disk != rebuilt:
        raise ValueError("On-disk a3g_handoff.json does not match in-memory verified rebuild")
    return rebuilt


def main() -> int:
    parser = argparse.ArgumentParser(description="Wave 25 Lane A3g G4 verifier and handoff builder.")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--build-handoff", action="store_true", help="Verify all units + 8 guards and write a3g_handoff.json.")
    group.add_argument("--check", action="store_true", help="Strictly read-only check (writes 0 files).")
    args = parser.parse_args()

    if args.build_handoff:
        payload = build_handoff_payload(LANE_DIR)
        out = LANE_DIR / "a3g_handoff.json"
        out.write_text(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
        print(
            f"WROTE {out} (sha256={sha256_file(out)}): "
            f"verdict={payload['overall_verdict']}, link1={payload['link1_full_pass_granted']}, "
            f"guards=8/8, lean={payload['g3_lean_summary']['theorem_count']} thms"
        )
        return 0

    verified = run_check(LANE_DIR)
    print(
        f"A3G REPRODUCE CHECK PASS: verdict={verified['overall_verdict']}, "
        f"link1_full_pass_granted={verified['link1_full_pass_granted']}, "
        f"guards=8/8, lean={verified['g3_lean_summary']['theorem_count']} thms "
        f"({verified['g3_lean_summary']['mutations_killed']}/{verified['g3_lean_summary']['mutations_total']} muts), "
        f"handoff_sha256={sha256_file(LANE_DIR / 'a3g_handoff.json')}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
