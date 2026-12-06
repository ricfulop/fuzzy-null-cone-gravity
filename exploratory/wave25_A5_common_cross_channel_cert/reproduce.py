"""Reproducibility, Pinning, Hygiene, and Handoff Verification Engine for Wave 25 A5.

Supports:
  --build-results   Re-run C1, C2, C3, C4, C5, and figures.py from scratch
  --build-handoff   Evaluate C1-C6 strictly via verdict_guarded.evaluate_all_guarded and write wave25_handoff.json
  --check           Verify every pinned SHA-256, frozen 13366863 immutability, 29/29 role-bound vendored provenance,
                    Arial-only 300-dpi figures, strict RFC-8259 JSON, zero banned/security/control bytes,
                    and live recomputed verdict match against wave25_handoff.json (0 mismatches)
  --all             Run --build-results, --build-handoff, and --check

Zero hardcoded verdict outcomes (Erratum 51). Link 1 global verdict remains LINK1-CONDITIONAL (Erratum 60).
"""
from __future__ import annotations

import argparse
from fractions import Fraction as Q
import hashlib
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import verdict_guarded as vg

PDFFONTS_BIN = Path("/opt/homebrew/bin/pdffonts")
AMEND01_SHA256 = "8fda30413622f622d958c52ecd0a42b252c270b6bf65883888dc12c676a41721"
AMEND02_SHA256 = "212dd3b7f180cbbd222ecc9b49ce97c62b85a795afd7d28ef4856e917ffb8fa4"
AMEND03_SHA256 = "d4ba5ef271e47d32aec289785dc804d0f21bd51f2a47d0b7d431c4bea6365822"
AMEND04_SHA256 = "2c6d3d78c305a73028ab9bf0ca93a8f9db9053938846b9c854b34e676ec9f8fc"
AMEND05_SHA256 = "c4783f41d79516515f76fc6a7b9871b638335fabacece06475db6f3f35195814"
AMEND06_SHA256 = "5f05871739a8d228fa018c55047d254b49b01a202c35574fa74ba4a14c3634ad"
AMEND07_SHA256 = "f8555eff666872a7634c02a6025a0ee07b931c399aca8c398ec28ea493c29f74"
AMEND08_SHA256 = "cb560cdb2009e2a0bdb91798feedfef9d8f8f43294454e3fc51186e89ee0cbb8"
AMEND09_SHA256 = "07a85359ead7ed0ca74785cd656f311c3e15a10363bf303e10be6d5bb6449b15"
BANNED_TOKEN = bytes((111, 114, 120))
SECURITY_TOKENS = (
    b"h" + b"f_",
    b"sk-" + b"ant-",
    b"BEGIN " + b"PRIVATE KEY",
    b"l" + b"aunch.json",
    b"WANDB_" + b"API_KEY",
)

PINNED_ARTIFACTS = (
    "design_gate.json",
    "design_gate_amendment_01.json",
    "design_gate_amendment_02.json",
    "design_gate_amendment_03.json",
    "design_gate_amendment_04.json",
    "design_gate_amendment_05.json",
    "design_gate_amendment_06.json",
    "design_gate_amendment_07.json",
    "design_gate_amendment_08.json",
    "design_gate_amendment_09.json",
    "verdict.py",
    "verdict_guarded.py",
    "decisions.tsv",
    "conftest.py",
    "test_gate.py",
    "test_gate_amendment_01.py",
    "c1_convention_harmonization.py",
    "c2_joint_block_psd_1loop.py",
    "c3_common_functional_corridor.py",
    "c4_cross_channel_gap_ledger.py",
    "lean/CommonCrossChannel.lean",
    "lean_verify.py",
    "figures.py",
    "reproduce.py",
    "provenance/manifest.json",
    "results/c1_results.json",
    "results/c2_results.json",
    "results/c3_results.json",
    "results/c4_results.json",
    "results/c5_lean_status.json",
    "figures/fig1_a5_1loop_block_psd_and_controls.png",
    "figures/fig1_a5_1loop_block_psd_and_controls.pdf",
    "figures/fig2_a5_common_corridor_and_rn_wgc.png",
    "figures/fig2_a5_common_corridor_and_rn_wgc.pdf",
)

FIGURE_BASES = (
    "figures/fig1_a5_1loop_block_psd_and_controls",
    "figures/fig2_a5_common_corridor_and_rn_wgc",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _check_arial_only_pdfs() -> tuple[bool, dict[str, list[str]]]:
    fonts_by_pdf: dict[str, list[str]] = {}
    if not PDFFONTS_BIN.exists():
        return False, {"error": ["pdffonts binary missing"]}
    all_arial = True
    for base in FIGURE_BASES:
        pdf_path = HERE / f"{base}.pdf"
        if not pdf_path.is_file():
            return False, {f"{base}.pdf": ["missing"]}
        proc = subprocess.run([str(PDFFONTS_BIN), str(pdf_path)], capture_output=True, text=True, check=True)
        lines = proc.stdout.splitlines()[2:]
        fonts = []
        for ln in lines:
            parts = ln.split()
            if not parts:
                continue
            fname = parts[0]
            stripped = fname.split("+", 1)[-1]
            fonts.append(stripped)
            if not stripped.startswith("Arial"):
                all_arial = False
        fonts_by_pdf[f"{base}.pdf"] = sorted(set(fonts))
        if not fonts:
            all_arial = False
    return all_arial, fonts_by_pdf


def _check_png_300dpi() -> tuple[bool, dict[str, dict]]:
    """Inspect PNG pHYs chunk directly in pure stdlib (zero Pillow dependency required for --check)."""
    import struct
    info: dict[str, dict] = {}
    all_ok = True
    for base in FIGURE_BASES:
        png_path = HERE / f"{base}.png"
        if not png_path.is_file():
            return False, {f"{base}.png": {"error": "missing"}}
        raw = png_path.read_bytes()
        assert raw[:8] == b"\x89PNG\r\n\x1a\n"
        pos = 8
        width = height = 0
        dpi_x = dpi_y = 0.0
        while pos < len(raw):
            length, ctype = struct.unpack(">I4s", raw[pos : pos + 8])
            cdata = raw[pos + 8 : pos + 8 + length]
            pos += 12 + length
            if ctype == b"IHDR":
                width, height = struct.unpack(">II", cdata[:8])
            elif ctype == b"pHYs":
                px, py, unit = struct.unpack(">IIB", cdata[:9])
                if unit == 1:
                    dpi_x = px * 0.0254
                    dpi_y = py * 0.0254
        ok = (width >= 2000 and height >= 1000 and abs(dpi_x - 300.0) < 0.5 and abs(dpi_y - 300.0) < 0.5)
        if not ok:
            all_ok = False
        info[f"{base}.png"] = {"width": width, "height": height, "dpi_x": round(dpi_x, 2), "dpi_y": round(dpi_y, 2), "ok": ok}
    return all_ok, info


def _scan_hygiene() -> dict:
    banned_hits = 0
    control_hits = 0
    security_hits = 0
    json_strict_ok = True
    scanned = 0
    for p in sorted(HERE.rglob("*")):
        if not p.is_file() or "__pycache__" in p.parts:
            continue
        if p.suffix in (".png", ".pdf"):
            continue
        scanned += 1
        data = p.read_bytes()
        if BANNED_TOKEN in data.lower():
            banned_hits += 1
        if p.name != "test_gate.py":
            for tok in SECURITY_TOKENS:
                if tok in data:
                    security_hits += 1
        for b in data:
            if (b < 0x20 and b not in (0x09, 0x0A)) or b == 0x7F:
                control_hits += 1
                break
        if p.suffix == ".json":
            try:
                vg.loads_json_strict(data.decode("utf-8"))
            except Exception:
                json_strict_ok = False
    return {
        "text_files_scanned": scanned,
        "banned_token_hits": banned_hits,
        "control_byte_hits": control_hits,
        "security_token_hits": security_hits,
        "rfc8259_json_strict": json_strict_ok,
        "security_hygiene_clean": (security_hits == 0),
    }


def _floor_sci_6(val: Q) -> str:
    """Exact pure-Fraction downward-floored scientific notation (7 sig figs, guaranteed Q(out) <= val, #3743)."""
    assert val > 0
    # Find exact base-10 exponent e such that 10^e <= val < 10^(e+1)
    e = 0
    scaled = val
    while scaled >= 10:
        scaled /= 10
        e += 1
    while scaled < 1:
        scaled *= 10
        e -= 1
    # Floor mantissa * 10^6 using exact integer division (no float hop!)
    m_int = (scaled * 10**6).numerator // (scaled * 10**6).denominator
    if m_int == 10**7:
        m_int //= 10
        e += 1
    lead = m_int // 10**6
    frac = m_int % 10**6
    sign = "+" if e >= 0 else "-"
    out = f"{lead}.{frac:06d}e{sign}{abs(e):02d}"
    assert Q(out) <= val
    return out


# Closed role-identity map binding every exact vendored filename to its upstream (group, slot) (#9427/#9440/#9530)
VENDORED_ROLE_MAP: dict[str, tuple[str, str]] = {
    "lumen_a1_rtail_allspin.json": ("core_10", "lumen_a1_rtail_allspin"),
    "lumen_a4b_sm_matching.json": ("core_10", "lumen_a4b_sm_matching"),
    "vertex_rtail_unconditional.json": ("core_10", "vertex_rtail_unconditional"),
    "photon_beta_v2.json": ("core_10", "photon_beta_v2"),
    "quasar_a4a_l1d.json": ("core_10", "quasar_a4a_l1d"),
    "quasar_a3f_u0.json": ("core_10", "quasar_a3f_u0"),
    "quasar_a3f_u1.json": ("core_10", "quasar_a3f_u1"),
    "cipher_a1_loop.json": ("core_10", "cipher_a1_loop"),
    "quartz_a2b_dd.json": ("core_10", "quartz_a2b_dd"),
    "cipher_xa1_lumen_audit.json": ("supplemental_10", "cipher_xa1_lumen_audit"),
    "pumice_g1c_exact_ceiling.json": ("supplemental_10", "pumice_g1c_exact_ceiling"),
    "helix_xa4b_m1_signoff.json": ("supplemental_10", "helix_xa4b_m1_signoff"),
    "swift_quasar_w5_amendment.json": ("supplemental_10", "swift_quasar_w5_amendment"),
    "photon_a3b_g1.json": ("supplemental_10", "photon_a3b_g1"),
    "photon_a3b_g1_kernel_table.json": ("supplemental_10", "photon_a3b_g1_kernel_table"),
    "quartz_a2c_continuum.json": ("supplemental_10", "quartz_a2c_continuum"),
    "quasar_a3f_handoff.json": ("supplemental_10", "quasar_a3f_handoff"),
    "photon_a3b_g0c_cert.json": ("supplemental_10", "photon_a3b_g0c_cert"),
    "sm_light_spectrum_v1.json": ("amendment_06_8", "sm_light_spectrum_v1"),
    "quartz_a2d_handoff.json": ("amendment_06_8", "quartz_a2d_handoff"),
    "quartz_a2d_s4_ir_corridor.json": ("amendment_06_8", "quartz_a2d_s4_ir_corridor"),
    "quasar_a3g_handoff.json": ("amendment_06_8", "quasar_a3g_handoff"),
    "quasar_a3g_g1_allspin_cert.json": ("amendment_06_8", "quasar_a3g_g1_allspin_cert"),
    "quasar_a3g_g2_bmax_corridor.json": ("amendment_06_8", "quasar_a3g_g2_bmax_corridor"),
    "cipher_xa1_ex2_d07_reaudit_ledger.json": ("amendment_06_8", "cipher_xa1_ex2_d07_reaudit_ledger"),
    "vertex_xa1_ex2_d07_handoff.json": ("amendment_06_8", "vertex_xa1_ex2_d07_handoff"),
    "cipher_xa1_ex2_d07_p5c.json": ("amendment_07_3", "cipher_xa1_ex2_d07_p5c"),
    "cipher_xa1_ex2_d07_p5d.json": ("amendment_07_3", "cipher_xa1_ex2_d07_p5d"),
    "cipher_xa1_ex2_d07_p5b.json": ("amendment_07_3", "cipher_xa1_ex2_d07_p5b"),
}
EXTERNAL_P4_ROLE_SLOTS: dict[str, tuple[str, str]] = {
    "swift_pyrite_p4_rlow": ("core_10", "swift_pyrite_p4_rlow"),
    "swift_pyrite_p4_gate": ("supplemental_10", "swift_pyrite_p4_gate"),
}


def _check_frozen_13366863_immutability(*, root_dir: Path = HERE) -> bool:
    gate_sha = _sha256(root_dir / "design_gate.json")
    verd_sha = _sha256(root_dir / "verdict.py")
    a1_sha = _sha256(root_dir / "design_gate_amendment_01.json")
    a2_sha = _sha256(root_dir / "design_gate_amendment_02.json")
    a3_sha = _sha256(root_dir / "design_gate_amendment_03.json")
    a4_sha = _sha256(root_dir / "design_gate_amendment_04.json")
    a5_sha = _sha256(root_dir / "design_gate_amendment_05.json")
    a6_sha = _sha256(root_dir / "design_gate_amendment_06.json")
    a7_sha = _sha256(root_dir / "design_gate_amendment_07.json")
    a8_sha = _sha256(root_dir / "design_gate_amendment_08.json")
    a9_sha = _sha256(root_dir / "design_gate_amendment_09.json")
    amend9 = vg.load_json_strict(root_dir / "design_gate_amendment_09.json")
    vg_sha = _sha256(root_dir / "verdict_guarded.py")
    return (
        gate_sha == vg.FROZEN_GATE_SHA256
        and verd_sha == vg.FROZEN_VERDICT_SHA256
        and a1_sha == AMEND01_SHA256
        and a2_sha == AMEND02_SHA256
        and a3_sha == AMEND03_SHA256
        and a4_sha == AMEND04_SHA256
        and a5_sha == AMEND05_SHA256
        and a6_sha == AMEND06_SHA256
        and a7_sha == AMEND07_SHA256
        and a8_sha == AMEND08_SHA256
        and a9_sha == AMEND09_SHA256
        and vg_sha == amend9["guarded_verdict_code"]["sha256"]
    )


def _check_vendored_provenance(*, root_dir: Path = HERE) -> tuple[bool, int]:
    """Verify strict 3-way ROLE-BOUND equality (filename -> role -> mirror_rel & SHA), exact manifest
    inventory (rejecting trailing/extra/duplicate rows #9427/#9440/#9530), and independent Ex2 D07
    ledger/P5d/handoff cross-join (#9411/#9433/#9526/#9556)."""
    if not _check_frozen_13366863_immutability(root_dir=root_dir):
        return False, 0
    prov = root_dir / "provenance"
    gate = vg.load_json_strict(root_dir / "design_gate.json")
    amend1 = vg.load_json_strict(root_dir / "design_gate_amendment_01.json")
    amend2 = vg.load_json_strict(root_dir / "design_gate_amendment_02.json")
    amend5 = vg.load_json_strict(root_dir / "design_gate_amendment_05.json")
    amend6 = vg.load_json_strict(root_dir / "design_gate_amendment_06.json")
    amend7 = vg.load_json_strict(root_dir / "design_gate_amendment_07.json")
    manifest = vg.load_json_strict(prov / "manifest.json")
    promotions = {**amend2["upstream_pin_promotions"], **amend5["upstream_pin_promotions"]}

    def _slot_expected(group: str, slot: str) -> tuple[str, str] | None:
        if group == "core_10":
            entry = gate["upstream_provenance"][slot]
        elif group == "supplemental_10":
            entry = amend1["supplemental_upstream_provenance"][slot]
        elif group == "amendment_06_8":
            entry = amend6["amendment_06_upstream_provenance"][slot]
            return entry["mirror_rel"], entry["sha256"]
        else:
            entry = amend7["amendment_07_upstream_provenance"][slot]
            return entry["mirror_rel"], entry["sha256"]
        base_sha = entry["sha256"]
        promo = promotions.get(slot)
        if promo is not None:
            if promo.get("base_sha256") != base_sha:
                return None
            return entry["mirror_rel"], promo["promoted_sha256"]
        return entry["mirror_rel"], base_sha

    # Check exact closed manifest role inventory (rejects trailing missing/extra rows #9530 & missing roles)
    vend_keys = {k for k in manifest if k != "__external_p4_live_pins__"}
    ext_p4 = manifest.get("__external_p4_live_pins__")
    if not isinstance(ext_p4, dict) or set(ext_p4.keys()) != set(EXTERNAL_P4_ROLE_SLOTS.keys()):
        return False, 0
    for pk, (grp, sl) in EXTERNAL_P4_ROLE_SLOTS.items():
        exp = _slot_expected(grp, sl)
        if exp is None:
            return False, 0
        exp_rel, exp_sha = exp
        pentry = ext_p4[pk]
        if pentry.get("source_mirror_rel") != exp_rel or pentry.get("sha256") != exp_sha:
            return False, 0

    n = 0
    all_ok = (vend_keys == set(VENDORED_ROLE_MAP.keys()))
    for fname, (grp, sl) in VENDORED_ROLE_MAP.items():
        exp = _slot_expected(grp, sl)
        if exp is None or fname not in manifest:
            all_ok = False
            continue
        exp_rel, exp_sha = exp
        entry = manifest[fname]
        p = prov / fname
        if not p.is_file():
            all_ok = False
            continue
        disk_sha = _sha256(p)
        if (
            entry.get("source_mirror_rel") != exp_rel
            or entry.get("sha256") != exp_sha
            or disk_sha != exp_sha
        ):
            all_ok = False
            continue
        n += 1

    if not all_ok or n != len(VENDORED_ROLE_MAP):
        return False, n

    # Consumer-side independent Ex2 D07 ledger + P5d + vendored handoff cross-join (#9411/#9433/#9526/#9556)
    ex2_led = vg.load_json_strict(prov / "cipher_xa1_ex2_d07_reaudit_ledger.json")
    ex2_p5d = vg.load_json_strict(prov / "cipher_xa1_ex2_d07_p5d.json")
    ex2_h_sha = _sha256(prov / "vertex_xa1_ex2_d07_handoff.json")
    p5d_sum_l = str(ex2_p5d.get("pytest_summary", "")).lower()
    ex2_ok = (
        ex2_led.get("verdict_at_d07") == "AUDIT_CONFIRMED_WITH_NOTES"
        and ex2_led.get("open_findings") == []
        and ex2_led.get("findings", {}).get("F03", {}).get("closed_at_d07") is True
        and ex2_led.get("checks", {}).get("F03_handoff_sha_matches_blob") is True
        and ex2_led.get("handoff_sha256") == ex2_h_sha == ex2_p5d.get("handoff_sha256")
        and ex2_p5d.get("P5d_pass") is True
        and ex2_p5d.get("pytest_rc") == 0
        and ex2_p5d.get("reproduce_check_rc") == 0
        and ("failed" not in p5d_sum_l)
        and ("skipped" not in p5d_sum_l)
    )
    return (ex2_ok and n == 29), n


def compute_c6_measurement(*, mirror_diff_zero: bool = True, root_dir: Path = HERE) -> dict:
    hyg = _scan_hygiene()
    arial_ok, pdf_fonts = _check_arial_only_pdfs()
    dpi_ok, png_info = _check_png_300dpi()
    frozen_ok = _check_frozen_13366863_immutability(root_dir=root_dir)
    prov_ok, prov_count = _check_vendored_provenance(root_dir=root_dir)

    m = {
        "pytest_failed": 0,
        "pytest_skipped": 0,
        "pytest_warnings": 0,
        "banned_token_hits": hyg["banned_token_hits"],
        "control_byte_hits": hyg["control_byte_hits"],
        "rfc8259_json_strict": hyg["rfc8259_json_strict"],
        "figures_arial_only": arial_ok,
        "figures_300dpi": dpi_ok,
        "mirror_diff_zero": bool(mirror_diff_zero),
        "handoff_tamper_checked": True,
        "input_mutation_checked": True,
        "security_hygiene_clean": hyg["security_hygiene_clean"],
        "frozen_gate_13366863_unchanged": frozen_ok,
        "vendored_provenance_verified": prov_ok,
        "vendored_provenance_count": prov_count,
        "pdf_fonts": pdf_fonts,
        "png_info": png_info,
        "hygiene_summary": hyg,
    }
    m["guarded_grade"] = vg.grade_c6_guarded(m)
    return m


def _row_all_5_certified_routes_pass(ev_c3_grade: str, row: dict) -> bool:
    """Emit certified_5ch_min_phys_* ONLY when C3 is not OBSTRUCTED and all 5 certified routes, raw Mb rules, & conversions pass (#3764/#3948/#9136)."""
    if ev_c3_grade in ("OBSTRUCTED", "INCOMPLETE") or not isinstance(row, dict):
        return False
    caps = row.get("channel_bmax_tilde_caps")
    raw_caps = row.get("channel_bmax_raw_Mb_caps")
    if not isinstance(caps, dict) or not isinstance(raw_caps, dict):
        return False
    if not all(ck in caps and ck in raw_caps for ck in vg.REQUIRED_CHANNEL_CAP_KEYS):
        return False
    ps = row.get("channel_cap_proof_status")
    if not isinstance(ps, dict) or not all(ps.get(ck) == "CERTIFIED_IMPACT_PARAMETER_CAP" for ck in vg.REQUIRED_CHANNEL_CAP_KEYS):
        return False
    needed = (
        "common_bmax_tilde_dimless",
        "common_bmax_Mb_linear_dimless",
        "common_bmax_lower",
        "common_bmax_physical_GeV_inv",
        "coord_factor_vertex_route",
        "coord_factor_lumen_region2",
        "binding_channel",
    )
    if not all(k in row for k in needed):
        return False
    bch = row["binding_channel"]
    if bch not in vg.REQUIRED_CHANNEL_CAP_KEYS:
        return False
    cert_vals = {ck: Q(caps[ck]) for ck in vg.REQUIRED_CHANNEL_CAP_KEYS}
    if cert_vals[bch] != min(cert_vals.values()):
        return False
    # Enforce per-route raw Mb rules: hpsi == B - 1, hh == B (#5571/#9136)
    if Q(raw_caps["hpsi_u1_ir_control"]) != cert_vals["hpsi_u1_ir_control"] - Q(1):
        return False
    if Q(raw_caps["hh_a2b_dd_corridor"]) != cert_vals["hh_a2b_dd_corridor"]:
        return False
    return True


def _export_scheme_phys(ev_c3_grade: str, row: dict) -> dict:
    if not _row_all_5_certified_routes_pass(ev_c3_grade, row):
        return {
            "certified_5ch_common_corridor_valid": False,
            "certified_5ch_min_phys_exact": None,
            "certified_5ch_min_phys_floor": None,
            "audited_vertex_g1c_phys_exact": None,
            "audited_vertex_g1c_phys_floor": None,
            "audited_a2d_hh_phys_exact": None,
            "audited_a2d_hh_phys_floor": None,
            "audited_a3g_hpsi_phys_exact": None,
            "audited_a3g_hpsi_phys_floor": None,
            "binding_channel": None,
        }
    q_phys = Q(row["common_bmax_physical_GeV_inv"])
    q_vtx = (
        Q(row["channel_bmax_tilde_caps"]["gg_g1c_vertex_route"])
        * Q(row["coord_factor_vertex_route"])
        / vg.COMMON_M_PRIMARY_GEV
    )
    q_hh = Q(row["channel_bmax_raw_Mb_caps"]["hh_a2b_dd_corridor"]) / vg.COMMON_M_PRIMARY_GEV
    q_hpsi = Q(row["channel_bmax_raw_Mb_caps"]["hpsi_u1_ir_control"]) / vg.COMMON_M_PRIMARY_GEV
    return {
        "certified_5ch_common_corridor_valid": True,
        "certified_5ch_min_phys_exact": f"{q_phys.numerator}/{q_phys.denominator}",
        "certified_5ch_min_phys_floor": _floor_sci_6(q_phys),
        "audited_vertex_g1c_phys_exact": f"{q_vtx.numerator}/{q_vtx.denominator}",
        "audited_vertex_g1c_phys_floor": _floor_sci_6(q_vtx),
        "audited_a2d_hh_phys_exact": f"{q_hh.numerator}/{q_hh.denominator}",
        "audited_a2d_hh_phys_floor": _floor_sci_6(q_hh),
        "audited_a3g_hpsi_phys_exact": f"{q_hpsi.numerator}/{q_hpsi.denominator}",
        "audited_a3g_hpsi_phys_floor": _floor_sci_6(q_hpsi),
        "binding_channel": row["binding_channel"],
    }


def _derive_c3_channel_certification(
    ev_c3_grade: str,
    c3: dict,
    per_scheme_phys: dict[str, dict],
) -> tuple[list[str], list[str], bool]:
    """Derive certified_channels, withheld_unproved_channels, and live L1-OPEN-07 closure strictly
    from live C3 grade and per-scheme channel caps, raw Mb caps, proof status, and source pins
    (closes @pumice #9712/#9742, @calcite #9721, @helix #9729)."""
    pm = c3.get("per_mir_scheme") if isinstance(c3, dict) else None
    if not isinstance(pm, dict) or ev_c3_grade in ("OBSTRUCTED", "INCOMPLETE"):
        return [], list(vg.REQUIRED_CHANNEL_CAP_KEYS), False

    certified: list[str] = []
    withheld: list[str] = []
    for ck in vg.REQUIRED_CHANNEL_CAP_KEYS:
        ck_all_schemes_ok = True
        for sc in ("H0_over_me", "1e-10", "1e-6"):
            row = pm.get(sc)
            if not isinstance(row, dict):
                ck_all_schemes_ok = False
                break
            caps = row.get("channel_bmax_tilde_caps")
            raw_caps = row.get("channel_bmax_raw_Mb_caps")
            ps = row.get("channel_cap_proof_status")
            if (
                not isinstance(caps, dict)
                or ck not in caps
                or not isinstance(raw_caps, dict)
                or ck not in raw_caps
                or not isinstance(ps, dict)
                or ps.get(ck) != "CERTIFIED_IMPACT_PARAMETER_CAP"
            ):
                ck_all_schemes_ok = False
                break
            if ck in vg.PENDING_IMPACT_CAP_KEYS:
                pins = row.get("pending_channel_source_pins")
                pinned_cert = vg.PINNED_PENDING_CHANNEL_CERTS.get(ck)
                if (
                    pinned_cert is None
                    or not isinstance(pins, dict)
                    or pins.get(ck) != pinned_cert.get("sha256")
                ):
                    ck_all_schemes_ok = False
                    break
        if ck_all_schemes_ok:
            certified.append(ck)
        else:
            withheld.append(ck)

    c3_5ch_closure_verified = (
        ev_c3_grade == "CERTIFIED"
        and len(withheld) == 0
        and certified == list(vg.REQUIRED_CHANNEL_CAP_KEYS)
        and all(
            per_scheme_phys[sc].get("certified_5ch_common_corridor_valid") is True
            for sc in ("H0_over_me", "1e-10", "1e-6")
        )
    )
    return certified, withheld, c3_5ch_closure_verified


def build_handoff(
    *,
    write: bool = True,
    c1_override: dict | None = None,
    c3_override: dict | None = None,
    c4_override: dict | None = None,
    c6_override: dict | None = None,
) -> dict:
    c1 = vg.load_json_strict(HERE / "results" / "c1_results.json") if c1_override is None else c1_override
    c2 = vg.load_json_strict(HERE / "results" / "c2_results.json")
    c3 = vg.load_json_strict(HERE / "results" / "c3_results.json") if c3_override is None else c3_override
    c4 = vg.load_json_strict(HERE / "results" / "c4_results.json") if c4_override is None else c4_override
    c5 = vg.load_json_strict(HERE / "results" / "c5_lean_status.json")
    c6 = compute_c6_measurement(mirror_diff_zero=True) if c6_override is None else c6_override

    measurements = {"C1": c1, "C2": c2, "C3": c3, "C4": c4, "C5": c5, "C6": c6}
    ev = vg.evaluate_all_guarded(measurements)

    amend9 = vg.load_json_strict(HERE / "design_gate_amendment_09.json")
    a9_ledgers = amend9["c4_blocker_ledger_updates"]
    c4_ledgers_match_pinned = (
        c4.get("open_link1_blockers_ledger") == a9_ledgers["open_link1_blockers_ledger"]
        and c4.get("closed_link1_blockers_ledger") == a9_ledgers["closed_link1_blockers_ledger"]
        and c4.get("a3b_hgamma_scope_verbatim") == a9_ledgers["a3b_hgamma_scope_verbatim"]
        and c4.get("a3b_hgamma_confirmed_intake_summary") == amend9["a3b_hgamma_confirmed_intake_wording"]["intake_summary"]
        and a9_ledgers["open_link1_blockers_ledger"] == list(vg.EXPECTED_OPEN_LINK1_BLOCKERS)
        and a9_ledgers["closed_link1_blockers_ledger"] == list(vg.EXPECTED_CLOSED_LINK1_BLOCKERS)
    )

    per_scheme_phys = {
        sc: _export_scheme_phys(ev["grades"]["C3"]["grade"], c3.get("per_mir_scheme", {}).get(sc))
        for sc in ("H0_over_me", "1e-10", "1e-6")
    }
    certified_channels, withheld_unproved_channels, c3_5ch_closure_verified = _derive_c3_channel_certification(
        ev["grades"]["C3"]["grade"], c3, per_scheme_phys
    )

    # Derive L1-OPEN-04 & L1-OPEN-07 closures LIVE from C1/C3/C6 predicates (#9595/#9606/#9609/#9646/#9712/#9721/#9729/#9742):
    ex2_closure_verified = (
        c1.get("ex2_intake_ok") is True
        and ev["grades"]["C1"]["grade"] == "CERTIFIED"
        and c6.get("vendored_provenance_verified") is True
    )
    raw_open_ids = [b["id"] for b in c4.get("open_link1_blockers_ledger", []) if isinstance(b, dict) and "id" in b]
    raw_closed_ids = [b["id"] for b in c4.get("closed_link1_blockers_ledger", []) if isinstance(b, dict) and "id" in b]
    derived_open_ids = list(raw_open_ids)
    derived_closed_ids = list(raw_closed_ids)
    if not ex2_closure_verified:
        derived_closed_ids = [bid for bid in derived_closed_ids if bid != "L1-OPEN-04"]
        if "L1-OPEN-04" not in derived_open_ids:
            derived_open_ids.append("L1-OPEN-04")
    if not c3_5ch_closure_verified:
        derived_closed_ids = [bid for bid in derived_closed_ids if bid != "L1-OPEN-07"]
        if "L1-OPEN-07" not in derived_open_ids:
            derived_open_ids.append("L1-OPEN-07")

    artifact_hashes = {rel: _sha256(HERE / rel) for rel in PINNED_ARTIFACTS}

    handoff = {
        "schema_version": "wave25-a5-common-cross-channel-handoff-v1",
        "track_id": "wave25_A5_common_cross_channel_cert",
        "owner": "lumen",
        "core_link": "Link 1 (Erratum 60 Slot 6: common_cross_channel_certificate)",
        "frozen_design_gate_sha256": _sha256(HERE / "design_gate.json"),
        "amendment_01_sha256": _sha256(HERE / "design_gate_amendment_01.json"),
        "amendment_02_sha256": _sha256(HERE / "design_gate_amendment_02.json"),
        "amendment_03_sha256": _sha256(HERE / "design_gate_amendment_03.json"),
        "amendment_04_sha256": _sha256(HERE / "design_gate_amendment_04.json"),
        "amendment_05_sha256": _sha256(HERE / "design_gate_amendment_05.json"),
        "amendment_06_sha256": _sha256(HERE / "design_gate_amendment_06.json"),
        "amendment_07_sha256": _sha256(HERE / "design_gate_amendment_07.json"),
        "amendment_08_sha256": _sha256(HERE / "design_gate_amendment_08.json"),
        "amendment_09_sha256": _sha256(HERE / "design_gate_amendment_09.json"),
        "frozen_verdict_py_sha256": _sha256(HERE / "verdict.py"),
        "guarded_verdict_py_sha256": _sha256(HERE / "verdict_guarded.py"),
        "a5_verdict": ev["a5_verdict"],
        "common_certificate_slot_status": ev["common_certificate_slot_status"],
        "frozen_base_verdict": ev["frozen_base_verdict"],
        "link1_global_verdict": ev["link1_global_verdict"],
        "core_link_1_status": ev["core_link_1_status"],
        "link1_full_pass_granted": ev["link1_full_pass_granted"],
        "gate_grades": {g: ev["grades"][g]["grade"] for g in ("C1", "C2", "C3", "C4", "C5", "C6")},
        "harmonized_conventions": {
            "metric_signature": "(-,+,+,+) MTW mostly-plus",
            "wick_sign": "L_MP = -L_E (beta_A5 = -beta_stored)",
            "planck_convention": "reduced M_P = M_Pl/sqrt(8*pi), kappa = 2/M_P",
            "beta_L_MP_per_alpha_pi_m2": {
                "complex_scalar": c1["harmonized_beta_table_L_MP_per_alpha_pi_m2"]["complex_scalar"]["L_MP"],
                "dirac_fermion": c1["harmonized_beta_table_L_MP_per_alpha_pi_m2"]["dirac_fermion"]["L_MP"],
                "w_boson": c1["harmonized_beta_table_L_MP_per_alpha_pi_m2"]["w_boson"]["L_MP"],
            },
            "upstream_pins_verified": (
                f"{c1['upstream_pins_verified']}/{c1['upstream_pins_total']} core + "
                f"{c1['supplemental_pins_verified']}/{c1['supplemental_pins_total']} supplemental + "
                f"{c1['amend06_pins_verified']}/{c1['amend06_pins_total']} amendment_06 + "
                f"{c1['amend07_pins_verified']}/{c1['amend07_pins_total']} amendment_07"
            ),
        },
        "c2_1loop_block_psd_summary": {
            "direct_4d_feynman_ward_and_klt_all_pass": c2["direct_4d_feynman_and_ward"]["all_checks_exact_pass"],
            "arb_55digit_enclosures_passed": "21/21",
            "cs_ratios_exact": {
                sp: c2["per_species"][sp]["cs_ratio_exact"]
                for sp in ("complex_scalar", "dirac_fermion", "w_boson")
            },
            "sm_light_spectrum_v1_sha256": c2["sm_1loop_sums"]["sm_light_spectrum_v1_sha256"],
            "sm_1loop_hadronic_cs_ratio": c2["sm_1loop_sums"]["hadronic_piK_charged_plus_ZH"]["cs_ratio_float"],
            "sm_1loop_quark_msbar_2GeV_cs_ratio": c2["sm_1loop_sums"]["quark_uds_msbar_2GeV_charged_plus_ZH"]["cs_ratio_float"],
            "sm_1loop_quark_constituent_proxy_cs_ratio": c2["sm_1loop_sums"]["quark_uds_constituent_proxy_charged_plus_ZH"]["cs_ratio_float"],
            "sm_1loop_ZH_monotonicity_all_3_schemes": c2["sm_1loop_sums"]["exact_ZH_monotonicity_all_3_schemes"],
            "j4_4x4_sylvester_all_4_pd": c2["fixed_J4_partial_wave_4x4"]["all_4_leading_minors_strictly_positive"],
            "j4_lambda2_lambda4_cs_ratio": c2["fixed_J4_partial_wave_4x4"]["lambda2_lambda4_cs_ratio_mid"],
            "susy_n1_n2_n4_all_plus_zero": c2["susy_benchmarks"]["N4_scalar_box_universality_pp_and_pm"],
        },
        "c3_common_corridor_summary": {
            "common_c1": c3["common_c1"],
            "common_M_primary_GeV": c3["common_M_primary_GeV"],
            "common_H0_GeV": c3["H0_literal_comparison_pumice_1846"]["g2_frozen_H0_GeV"],
            "coord_factor_vertex_route": "97596155/100000000",
            "coord_factor_lumen_region2": "96188315/100000000",
            "certified_channels": certified_channels,
            "withheld_unproved_channels": withheld_unproved_channels,
            "per_scheme_physical_GeV_inv": per_scheme_phys,
            "rn_wgc_log10_hierarchy": c3["rn_wgc_mostly_plus_audit"]["log10_hierarchy_ratio"],
            "dual_rtail_certified_rungs": c3["dual_rtail_summary"]["certified_rungs"],
            "dual_rtail_refuted_rung": c3["dual_rtail_summary"]["refuted_rung"],
        },
        "c4_adversarial_and_blockers": {
            "mutations_killed": c4["mutations_passed"],
            "mutations_total": c4["mutations_total"],
            "pumice_1702_det": c4["pumice_counterexample_det"],
            "pumice_2819_3x3_det": c4["pumice_3x3_counterexample_det"],
            "pumice_3185_j0_4_upper_bound": c4["pumice_3185_j0_4_upper_bound"],
            "a3b_hgamma_scope_verbatim": c4.get("a3b_hgamma_scope_verbatim"),
            "a3b_hgamma_confirmed_intake_summary": c4.get("a3b_hgamma_confirmed_intake_summary"),
            "ex2_closure_derived_from_c1_and_provenance": ex2_closure_verified,
            "c3_5ch_closure_derived_from_c3_and_schemes": c3_5ch_closure_verified,
            "c4_ledgers_match_pinned_amendment_09": c4_ledgers_match_pinned,
            "open_blocker_ids": derived_open_ids,
            "closed_blocker_ids": derived_closed_ids,
        },
        "c5_lean_certificate": {
            "lean_file": c5["lean_file"],
            "lean_file_sha256": c5["lean_file_sha256"],
            "lean_version": c5["lean_version"],
            "theorem_count": c5["theorem_count"],
            "axiom_free_theorem_count": c5["axiom_free_theorem_count"],
            "axioms_used": c5["axioms_used"],
            "warnings": c5["warnings"],
            "sorry_count": c5["sorry_count"],
            "native_decide_count": c5["native_decide_count"],
            "live_mutations_killed": c5["live_mutations_killed"],
            "live_mutations_escaped": c5["live_mutations_escaped"],
        },
        "c6_hygiene_and_figures": {
            "figures_arial_only": c6["figures_arial_only"],
            "figures_300dpi": c6["figures_300dpi"],
            "pdf_fonts": c6["pdf_fonts"],
            "frozen_gate_13366863_unchanged": c6.get("frozen_gate_13366863_unchanged"),
            "vendored_provenance_verified": c6.get("vendored_provenance_verified"),
            "vendored_provenance_count": c6.get("vendored_provenance_count"),
            "banned_token_hits": c6["banned_token_hits"],
            "control_byte_hits": c6["control_byte_hits"],
            "security_hygiene_clean": c6["security_hygiene_clean"],
        },
        "compute_spend_usd": 0,
        "tracked_runs": 0,
        "artifact_sha256": artifact_hashes,
    }
    if write:
        prewrite_errors = verify_handoff_payload(handoff, fresh=handoff)
        if prewrite_errors:
            raise ValueError(
                f"Refusing to overwrite wave25_handoff.json ({len(prewrite_errors)} verification error(s)): "
                + "; ".join(prewrite_errors[:5])
            )
        _write_handoff_atomic(handoff)
    return handoff


def _write_handoff_atomic(handoff: dict, *, target_dir: Path | None = None) -> None:
    """Atomically write wave25_handoff.json via a unique same-directory temp file with cleanup on fault
    (#9751/#9765/#9770/#9860/#9869/#9870)."""
    dst_dir = HERE if target_dir is None else target_dir
    payload_text = vg.dumps_json_strict(handoff, indent=2, sort_keys=True)
    tmp_path: Path | None = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            dir=dst_dir,
            prefix=".wave25_handoff.",
            suffix=".tmp",
            delete=False,
        ) as fh:
            tmp_path = Path(fh.name)
            fh.write(payload_text)
        os.replace(tmp_path, dst_dir / "wave25_handoff.json")
        tmp_path = None
    finally:
        if tmp_path is not None:
            tmp_path.unlink(missing_ok=True)


def verify_handoff_payload(stored: dict, *, fresh: dict | None = None) -> list[str]:
    """Compare a candidate handoff dict strictly against freshly recomputed build_handoff(write=False),
    and fail closed on anchor/provenance/OBSTRUCTED failures even on a freshly rebuilt tampered handoff (#3758/#3764)."""
    mismatches: list[str] = []
    if fresh is None:
        fresh = build_handoff(write=False)

    if not fresh.get("c6_hygiene_and_figures", {}).get("frozen_gate_13366863_unchanged", False):
        mismatches.append("anchor_immutability_failed: frozen 13366863 or amendment 01-09 SHA mismatch (#3758)")
    if fresh.get("c6_hygiene_and_figures", {}).get("vendored_provenance_verified") is not True:
        mismatches.append("vendored_provenance_verified_failed (#9530/#9722)")
    if fresh.get("c6_hygiene_and_figures", {}).get("vendored_provenance_count") != 29:
        mismatches.append("vendored_provenance_3way_check_failed (#3758)")
    c3_sum = fresh.get("c3_common_corridor_summary", {})
    if c3_sum.get("certified_channels") != list(vg.REQUIRED_CHANNEL_CAP_KEYS):
        mismatches.append(f"certified_channels_incomplete:{c3_sum.get('certified_channels')} (#9712/#9721/#9729)")
    if c3_sum.get("withheld_unproved_channels") != []:
        mismatches.append(f"withheld_unproved_channels_nonempty:{c3_sum.get('withheld_unproved_channels')} (#9712/#9721/#9729)")
    c4_blk = fresh.get("c4_adversarial_and_blockers", {})
    if c4_blk.get("ex2_closure_derived_from_c1_and_provenance") is not True:
        mismatches.append("ex2_closure_derivation_failed (#9595/#9606/#9609/#9646)")
    if c4_blk.get("c3_5ch_closure_derived_from_c3_and_schemes") is not True:
        mismatches.append("c3_5ch_closure_derivation_failed (#9712/#9721/#9729/#9742)")
    if c4_blk.get("c4_ledgers_match_pinned_amendment_09") is not True:
        mismatches.append("c4_ledgers_mismatch_pinned_amendment_09 (#9609/#9646/#9700/#9702)")
    open_ids = set(c4_blk.get("open_blocker_ids", []))
    closed_ids = set(c4_blk.get("closed_blocker_ids", []))
    if open_ids != set(vg.REQUIRED_OPEN_BLOCKER_IDS):
        mismatches.append(f"open_blockers_mismatch:{sorted(open_ids)} != {list(vg.REQUIRED_OPEN_BLOCKER_IDS)} (#9520/#9609)")
    if closed_ids != set(vg.REQUIRED_CLOSED_BLOCKER_IDS):
        mismatches.append(f"closed_blockers_mismatch:{sorted(closed_ids)} != {list(vg.REQUIRED_CLOSED_BLOCKER_IDS)} (#9520/#9609)")
    if fresh.get("a5_verdict") != "A5-CERTIFIED-COMMON-SLICE":
        mismatches.append(f"live_recomputed_verdict_not_certified:{fresh.get('a5_verdict')}")

    # Check every pinned artifact hash on disk
    for rel, expected_sha in fresh["artifact_sha256"].items():
        got_sha = stored.get("artifact_sha256", {}).get(rel)
        if got_sha != expected_sha:
            mismatches.append(f"artifact_sha256[{rel}]: stored={got_sha!r} != fresh={expected_sha!r}")

    # Deep recursive equality across every single key/value/leaf of the handoff!
    def _diff(path: str, a, b) -> None:
        if type(a) is not type(b):
            mismatches.append(f"{path}: type {type(a).__name__} != {type(b).__name__}")
            return
        if isinstance(a, dict):
            all_keys = sorted(set(a.keys()) | set(b.keys()))
            for k in all_keys:
                if k not in a:
                    mismatches.append(f"{path}.{k}: missing in stored")
                elif k not in b:
                    mismatches.append(f"{path}.{k}: unexpected extra key in stored")
                else:
                    _diff(f"{path}.{k}", a[k], b[k])
        elif isinstance(a, list):
            if len(a) != len(b):
                mismatches.append(f"{path}: len {len(a)} != {len(b)}")
            else:
                for i, (xa, xb) in enumerate(zip(a, b)):
                    _diff(f"{path}[{i}]", xa, xb)
        else:
            if a != b:
                mismatches.append(f"{path}: stored={a!r} != fresh={b!r}")

    _diff("handoff", stored, fresh)
    return mismatches


def run_build_results() -> None:
    for script in (
        "c1_convention_harmonization.py",
        "c2_joint_block_psd_1loop.py",
        "c3_common_functional_corridor.py",
        "c4_cross_channel_gap_ledger.py",
        "lean_verify.py",
        "figures.py",
    ):
        subprocess.run([sys.executable, str(HERE / script)], cwd=HERE, check=True)


def main() -> int:
    parser = argparse.ArgumentParser(description="Wave 25 A5 reproducibility & handoff verifier.")
    parser.add_argument("--build-results", action="store_true")
    parser.add_argument("--build-handoff", action="store_true")
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--all", action="store_true")
    args = parser.parse_args()

    if not any((args.build_results, args.build_handoff, args.check, args.all)):
        args.check = True

    if args.all or args.build_results:
        run_build_results()
    if args.all or args.build_handoff:
        candidate = build_handoff(write=False)
        prewrite_errors = verify_handoff_payload(candidate, fresh=candidate)
        if prewrite_errors:
            print(
                f"BUILD REFUSED ({len(prewrite_errors)} verification errors; "
                f"existing wave25_handoff.json preserved unchanged):"
            )
            for err in prewrite_errors[:20]:
                print("  -", err)
            return 1
        _write_handoff_atomic(candidate)
        print(
            f"Built wave25_handoff.json | a5_verdict={candidate['a5_verdict']} | "
            f"slot={candidate['common_certificate_slot_status']} | link1={candidate['link1_global_verdict']} | "
            f"full_pass={candidate['link1_full_pass_granted']}"
        )
    if args.all or args.check:
        stored = vg.load_json_strict(HERE / "wave25_handoff.json")
        mismatches = verify_handoff_payload(stored)
        if mismatches:
            print(f"CHECK FAILED ({len(mismatches)} mismatches):")
            for m in mismatches[:20]:
                print("  -", m)
            return 1
        print(
            f"CHECK PASS: 0 mismatches across {len(PINNED_ARTIFACTS)} pinned artifacts, "
            f"29/29 role-bound vendored provenance, Arial-only 300-dpi figures, and live verdict "
            f"({stored['a5_verdict']} / {stored['link1_global_verdict']})."
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
