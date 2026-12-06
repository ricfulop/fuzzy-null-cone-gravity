"""Generate deterministic, pure-ASCII ISO 32000 Arial-only PDF and UTF-8 SVG
summary figure for Wave 25 Lane C2c.

All PDF streams are encoded with standard ISO 32000 /ASCIIHexDecode (hex digits
0-9A-F only) so the committed PDF preserves exact embedded Arial TrueType fonts
(verifiable with `pdffonts`) while containing zero C0 control bytes and strictly
valid UTF-8 text (preserving frozen Task-0 test_gate.py 0-byte untouched).
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import tempfile
from pathlib import Path
from typing import Dict, Tuple

os.environ.setdefault("MPLBACKEND", "Agg")
os.environ.setdefault("SOURCE_DATE_EPOCH", "0")

import matplotlib
import matplotlib.pyplot as plt
import numpy as np


LANE_DIR = Path(__file__).resolve().parent
RESULTS_DIR = LANE_DIR / "results"
FIG_DIR = LANE_DIR / "figures"
BANNED_TOKEN = chr(111) + chr(114) + chr(120)


def _convert_pdf_to_ascii_hex(raw_pdf: bytes) -> bytes:
    """Re-encode all PDF binary streams with standard ISO 32000 /ASCIIHexDecode
    and rebuild the xref table cleanly so the PDF is 100% printable 7-bit ASCII.
    """
    m_start = re.search(rb"startxref\s+(\d+)\s+%%EOF\s*$", raw_pdf)
    if not m_start:
        raise ValueError("Malformed PDF: missing startxref/EOF")
    xref_pos = int(m_start.group(1))
    xref_section = raw_pdf[xref_pos:]
    m_trailer = re.search(rb"trailer\s*(<<.*?>>)\s*startxref", xref_section, re.S)
    if not m_trailer:
        raise ValueError("Malformed PDF: missing trailer dictionary")
    trailer_dict = m_trailer.group(1)

    # Parse classic xref table entries
    xref_lines = xref_section[: m_trailer.start()].splitlines()
    offsets: Dict[int, int] = {}
    i = 0
    while i < len(xref_lines):
        line = xref_lines[i].strip()
        if line == b"xref" or not line:
            i += 1
            continue
        parts = line.split()
        if len(parts) == 2 and parts[0].isdigit() and parts[1].isdigit():
            start_obj = int(parts[0])
            count = int(parts[1])
            for k in range(count):
                entry = xref_lines[i + 1 + k].strip().split()
                if len(entry) >= 3 and entry[2] == b"n":
                    offsets[start_obj + k] = int(entry[0])
            i += 1 + count
        else:
            i += 1

    if not offsets:
        raise ValueError("Malformed PDF: empty xref table")

    max_obj = max(offsets.keys())
    sorted_offsets = sorted((off, oid) for oid, off in offsets.items())
    end_bounds: Dict[int, int] = {}
    for idx, (off, oid) in enumerate(sorted_offsets):
        next_off = sorted_offsets[idx + 1][0] if idx + 1 < len(sorted_offsets) else xref_pos
        end_bounds[oid] = next_off

    # First pass: resolve simple integer objects (used by indirect /Length K 0 R)
    int_objs: Dict[int, int] = {}
    for oid, off in offsets.items():
        chunk = raw_pdf[off : end_bounds[oid]]
        m_int = re.match(rb"^\d+\s+0\s+obj\s+(\d+)\s+endobj", chunk, re.S)
        if m_int:
            int_objs[oid] = int(m_int.group(1))

    # Second pass: rewrite each object; convert every stream to /ASCIIHexDecode
    out_parts = [b"%PDF-1.4\n%ASCII-ISO32000-HEX\n"]
    cur_pos = len(out_parts[0])
    new_offsets: Dict[int, int] = {}

    for oid in range(1, max_obj + 1):
        if oid not in offsets:
            continue
        off = offsets[oid]
        chunk = raw_pdf[off : end_bounds[oid]]
        m_hdr = re.match(rb"^(\d+\s+0\s+obj)\s*", chunk)
        if not m_hdr:
            raise ValueError(f"Could not parse header for PDF object {oid}")
        obj_hdr = m_hdr.group(1)
        rest = chunk[m_hdr.end() :]

        # Detect whether this object contains a stream (dictionary followed by stream)
        m_stream = re.match(rb"^(<<.*?>>)\s*stream(\r\n|\n)", rest, re.S)
        if m_stream:
            dict_bytes = m_stream.group(1)
            stream_data_start = m_stream.end()
            # Determine exact raw byte length of stream
            m_len_ref = re.search(rb"/Length\s+(\d+)\s+0\s+R", dict_bytes)
            m_len_dir = re.search(rb"/Length\s+(\d+)\b(?!\s+0\s+R)", dict_bytes)
            if m_len_ref:
                raw_len = int_objs[int(m_len_ref.group(1))]
            elif m_len_dir:
                raw_len = int(m_len_dir.group(1))
            else:
                raise ValueError(f"PDF stream object {oid} missing /Length")

            raw_stream = rest[stream_data_start : stream_data_start + raw_len]
            after_stream = rest[stream_data_start + raw_len :].lstrip(b"\r\n")
            if not after_stream.startswith(b"endstream"):
                raise ValueError(f"PDF stream object {oid} length mismatch before endstream")

            hex_upper = raw_stream.hex().upper()
            hex_lines = [hex_upper[j : j + 76] for j in range(0, len(hex_upper), 76)]
            hex_bytes = ("\n".join(hex_lines) + ">").encode("ascii")

            # Update /Length to direct byte length of ASCIIHex stream
            new_dict = dict_bytes
            if m_len_ref:
                new_dict = re.sub(
                    rb"/Length\s+\d+\s+0\s+R",
                    f"/Length {len(hex_bytes)}".encode("ascii"),
                    new_dict,
                    count=1,
                )
            else:
                new_dict = re.sub(
                    rb"/Length\s+\d+\b",
                    f"/Length {len(hex_bytes)}".encode("ascii"),
                    new_dict,
                    count=1,
                )

            # Prepend /ASCIIHexDecode to /Filter chain
            if re.search(rb"/Filter\s*\[", new_dict):
                new_dict = re.sub(rb"/Filter\s*\[", b"/Filter [ /ASCIIHexDecode ", new_dict, count=1)
            elif re.search(rb"/Filter\s*/([A-Za-z0-9]+)", new_dict):
                new_dict = re.sub(
                    rb"/Filter\s*/([A-Za-z0-9]+)",
                    rb"/Filter [ /ASCIIHexDecode /\1 ]",
                    new_dict,
                    count=1,
                )
            else:
                new_dict = new_dict[:-2] + b" /Filter /ASCIIHexDecode >>"

            obj_bytes = (
                obj_hdr + b"\n" + new_dict + b"\nstream\n" + hex_bytes + b"\nendstream\nendobj\n"
            )
        else:
            m_end = re.search(rb"endobj\s*$", rest)
            body = rest[: m_end.start()].strip() if m_end else rest.strip()
            obj_bytes = obj_hdr + b"\n" + body + b"\nendobj\n"

        new_offsets[oid] = cur_pos
        out_parts.append(obj_bytes)
        cur_pos += len(obj_bytes)

    new_xref_pos = cur_pos
    xref_out = [f"xref\n0 {max_obj + 1}\n0000000000 65535 f \n".encode("ascii")]
    for oid in range(1, max_obj + 1):
        if oid in new_offsets:
            xref_out.append(f"{new_offsets[oid]:010d} 00000 n \n".encode("ascii"))
        else:
            xref_out.append(b"0000000000 65535 f \n")
    out_parts.extend(xref_out)
    out_parts.append(
        b"trailer\n"
        + trailer_dict
        + f"\nstartxref\n{new_xref_pos}\n%%EOF\n".encode("ascii")
    )
    result = b"".join(out_parts)

    # Strict ASCII / zero C0 / zero banned-token verification
    for b in result:
        if (b < 32 and b not in (9, 10, 13)) or b > 126:
            raise ValueError(f"Non-ASCII or C0 byte {b} remained in ASCIIHex PDF")
    if BANNED_TOKEN in result.decode("ascii").lower():
        raise ValueError("Banned token detected in generated PDF")
    return result


def verify_pdf_arial_only(pdf_path: Path) -> list[str]:
    """Verify via `pdffonts` that every embedded font is Arial TrueType / CID TrueType."""
    proc = subprocess.run(["pdffonts", str(pdf_path)], capture_output=True, text=True, check=True)
    lines = [ln for ln in proc.stdout.splitlines() if ln.strip()]
    if len(lines) < 3:
        raise RuntimeError(f"pdffonts returned no fonts for {pdf_path}:\n{proc.stdout}")
    fonts: list[str] = []
    for row in lines[2:]:
        cols = row.split()
        fname = cols[0]
        is_tt = ("truetype" in row.lower()) and ("type 3" not in row.lower())
        is_arial = "arial" in fname.lower()
        fonts.append(fname)
        if not (is_arial and is_tt):
            raise RuntimeError(f"Non-Arial or non-TrueType font detected in PDF: {row}")
    return fonts


def build_figure(*, png_preview_path: Path | None = None) -> Tuple[Path, Path, list[str]]:
    p2 = json.loads((RESULTS_DIR / "P2_gs_anomalies_and_ky_unification.json").read_text(encoding="utf-8"))
    p4 = json.loads(
        (RESULTS_DIR / "P4_holomorphic_masses_and_dilaton_racetrack.json").read_text(encoding="utf-8")
    )

    matplotlib.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "mathtext.fontset": "custom",
            "mathtext.rm": "Arial",
            "mathtext.it": "Arial:italic",
            "mathtext.bf": "Arial:bold",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "svg.hashsalt": "wave25_c2c_nonclass3_v1",
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.9,
            "xtick.labelsize": 8.4,
            "ytick.labelsize": 8.4,
            "axes.labelsize": 9.3,
            "axes.titlesize": 9.8,
        }
    )

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.9), dpi=300)
    fig.subplots_adjust(left=0.068, right=0.985, top=0.83, bottom=0.17, wspace=0.25)

    # ---- Panel (a): k_Y = 11/3 Weak Mixing Angle Obstruction ----
    rg = p2["one_loop_rg_scenarios"]
    labels_a = [
        "Canonical SU(5)\ntree (k_Y = 5/3)",
        "Experimental\nM_Z target",
        "BKK Z3 tree\n(k_Y = 11/3)",
        "BKK 1-loop\npure MSSM",
        "BKK 1-loop\nfull Table 2",
    ]
    vals_a = [
        3.0 / 8.0,
        0.23122,
        3.0 / 14.0,
        rg["pure_MSSM_below_Ms"]["predicted_sin2_theta_W_MZ"],
        rg["full_Table2_light_to_MZ"]["predicted_sin2_theta_W_MZ"],
    ]
    colors_a = ["#4C78A8", "#2CA02C", "#E45756", "#D62728", "#9E1B1B"]
    x_a = np.arange(len(labels_a))
    bars = ax1.bar(x_a, vals_a, width=0.56, color=colors_a, edgecolor="#222222", linewidth=0.7)
    ax1.axhline(0.23122, color="#2CA02C", linestyle="--", linewidth=1.1, zorder=1)
    for bar, val in zip(bars, vals_a):
        ax1.text(
            bar.get_x() + bar.get_width() / 2.0,
            val - 0.012,
            f"{val:.4f}",
            ha="center",
            va="top",
            fontsize=8.2,
            fontweight="bold",
            color="#FFFFFF",
        )
    ax1.set_xticks(x_a)
    ax1.set_xticklabels(labels_a, fontsize=7.9)
    ax1.set_ylim(0.0, 0.44)
    ax1.set_ylabel("Weak mixing angle  sin^2(theta_W)")
    ax1.set_title("(a) BKK-Z3-L30 Exact k_Y = 11/3 Obstruction", fontweight="bold", pad=9)
    ax1.grid(axis="y", linestyle=":", alpha=0.45)
    ax1.set_axisbelow(True)
    ax1.text(
        0.975,
        0.96,
        "P3 Singlet No-Go (SM + hidden color):\n"
        "Q_X . Q_A = 0  (FI xi_X = 0)\n"
        "f_2: Q_X = +1; 12 other singlets: 0\n"
        "0 negative singlets => U(1)_X unbroken\n"
        "Populated rank 7 (5 U(1)s), SNF = [1]^7",
        transform=ax1.transAxes,
        ha="right",
        va="top",
        multialignment="left",
        fontsize=7.2,
        bbox=dict(boxstyle="round,pad=0.38", facecolor="#F8F9FA", edgecolor="#888888", linewidth=0.7),
    )

    # ---- Panel (b): 60-Digit SUGRA Racetrack Re(S) vs String Coupling g_s ----
    rows = p4["table3_60digit_sugra_audit"]
    idx_b = np.arange(1, len(rows) + 1)
    res_vals = [float(r["exact_ReS_Ms_units"]) for r in rows]
    gs_vals = [float(r["g_str_equals_1_over_sqrt_ReS"]) for r in rows]

    ax2.axhspan(1.65, 2.35, color="#E6F4EA", alpha=0.85, zorder=0, label="Weak-coupling MSSM band (Re S ~ 2)")
    ax2.axhspan(0.0, 1.08, color="#FDECEA", alpha=0.75, zorder=0, label="Strong-coupling Re(S) <= 1.08 (g_s >= 0.96)")
    ax2.plot(idx_b, res_vals, "o-", color="#1F77B4", linewidth=1.8, markersize=6.2, label="60-digit SUGRA Re(S) (Table 3)")
    ax2.plot(idx_b, gs_vals, "s--", color="#D62728", linewidth=1.6, markersize=5.8, label="String coupling g_s = Re(S)^(-1/2)")
    ax2.axhline(2.0, color="#2CA02C", linestyle=":", linewidth=1.1)
    for x, rv, gv in zip(idx_b, res_vals, gs_vals):
        # Place labels cleanly avoiding crossing near T3-1/T3-2 where Re(S) ~ 1.03 and g_s ~ 0.98
        if rv >= gv:
            ax2.text(x, rv + 0.065, f"{rv:.2f}", ha="center", va="bottom", fontsize=7.6, color="#1F77B4", fontweight="bold")
            ax2.text(x, gv - 0.085, f"{gv:.2f}", ha="center", va="top", fontsize=7.6, color="#B22222", fontweight="bold")
        else:
            ax2.text(x, rv - 0.085, f"{rv:.2f}", ha="center", va="top", fontsize=7.6, color="#1F77B4", fontweight="bold")
            ax2.text(x, gv + 0.065, f"{gv:.2f}", ha="center", va="bottom", fontsize=7.6, color="#B22222", fontweight="bold")

    ax2.set_xticks(idx_b)
    ax2.set_xticklabels([f"T3-{i}" for i in idx_b], fontsize=8.2)
    ax2.set_xlim(0.5, 6.5)
    ax2.set_ylim(0.12, 2.42)
    ax2.set_xlabel("arXiv:1603.08313v1 Table 3 benchmark row")
    ax2.set_ylabel("Dilaton VEV Re(S)  and  coupling g_s")
    ax2.set_title("(b) 60-Digit SUGRA Racetrack vs Weak-Coupling Control", fontweight="bold", pad=9)
    ax2.grid(True, linestyle=":", alpha=0.45)
    ax2.legend(loc="upper right", fontsize=7.2, frameon=True, facecolor="white", framealpha=0.94)
    ax2.text(
        0.025,
        0.035,
        "DFP 2604.07950 non-Class-3 controls:\n"
        "Class 0: 12 moduli | Class 1b: 0 N=1 Heavy Higgs | Class 2a: 0 exotic-free",
        transform=ax2.transAxes,
        ha="left",
        va="bottom",
        fontsize=6.9,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#FFFDF5", edgecolor="#999999", linewidth=0.7),
    )

    fig.suptitle(
        "Wave 25 Lane C2c: Non-Class-3 Asymmetric Orbifold Preflight -- BKK-Z3-L30 (arXiv:1603.08313v1) Scoped Obstructions",
        fontsize=10.6,
        fontweight="bold",
        y=0.955,
    )

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    pdf_path = FIG_DIR / "c2c_nonclass3_asym_orbifold_summary.pdf"
    svg_path = FIG_DIR / "c2c_nonclass3_asym_orbifold_summary.svg"

    with tempfile.TemporaryDirectory(prefix="c2c_fig_") as td:
        raw_pdf_path = Path(td) / "raw.pdf"
        fig.savefig(
            raw_pdf_path,
            dpi=300,
            metadata={
                "Title": "Wave 25 Lane C2c Summary",
                "Author": "Wave 25 Lane C2c",
                "Creator": "matplotlib",
                "Producer": "matplotlib",
                "CreationDate": None,
            },
        )
        ascii_pdf_bytes = _convert_pdf_to_ascii_hex(raw_pdf_path.read_bytes())
        pdf_path.write_bytes(ascii_pdf_bytes)

    fig.savefig(svg_path, format="svg", metadata={"Date": None, "Creator": "matplotlib"})
    # Verify SVG is clean UTF-8 without C0 bytes or banned token
    svg_raw = svg_path.read_bytes()
    for b in svg_raw:
        if b < 32 and b not in (9, 10, 13):
            raise ValueError(f"C0 byte {b} in generated SVG")
    if BANNED_TOKEN in svg_raw.decode("utf-8").lower():
        raise ValueError("Banned token detected in generated SVG")

    if png_preview_path is not None:
        png_preview_path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(png_preview_path, dpi=300)

    plt.close(fig)
    fonts = verify_pdf_arial_only(pdf_path)
    return pdf_path, svg_path, fonts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Build Wave 25 Lane C2c summary figure.")
    parser.add_argument("--png-preview", type=Path, default=None, help="Optional PNG render path outside lane.")
    args = parser.parse_args()
    pdf_p, svg_p, fonts_used = build_figure(png_preview_path=args.png_preview)
    print(f"FIGURES WRITTEN: {pdf_p.name}, {svg_p.name}; PDF fonts={fonts_used}")
