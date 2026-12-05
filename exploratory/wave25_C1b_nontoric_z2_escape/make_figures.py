"""Probe G6: Publication-quality 300-dpi Arial-only 4-panel summary figure for Wave 25 C1b.

Generates:
  - figures/c1b_nontoric_z2_escape_summary.png (300 dpi)
  - figures/c1b_nontoric_z2_escape_summary.pdf (vector TrueType Arial only; zero DejaVu/Type3)
"""
from __future__ import annotations

from fractions import Fraction as Fr
import hashlib
import itertools
import json
from pathlib import Path
import shutil
import subprocess
import sys
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))


def _load_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _collect_4254_clean_denominators(lane_dir: Path) -> dict[str, list[int]]:
    """Collect exact reduced denominators of G4^2 across all 4,254 chirality-clean dP2-dP8 splits (14,698 screened)."""
    import crosscheck_zero_import as xc

    p3_data = _load_json(lane_dir / "inputs_snapshot" / "c1_p3_results.json")
    buckets: dict[str, list[int]] = {"n_nz_clean": [], "n0_dp2_dp7_clean": [], "dp8_q0_clean": []}
    dmax_tbl = {
        (2, 0): 1, (2, 1): 1, (3, 0): 1, (3, 1): 2, (4, 0): 2, (4, 1): 2,
        (5, 0): 2, (5, 1): 3, (6, 0): 3, (6, 1): 5, (7, 0): 5, (7, 1): 8, (8, 0): 11,
    }

    def _parts_desc(slots: int, max_v: int, rsum: int, rsq: int) -> list[tuple[int, ...]]:
        if slots == 0:
            return [()] if (rsum == 0 and rsq == 0) else []
        if rsum < 0 or rsq < 0 or rsum > slots * max_v or rsq > slots * max_v * max_v or rsum * rsum > slots * rsq:
            return []
        out_p: list[tuple[int, ...]] = []
        lo = max(0, rsum - (slots - 1) * max_v)
        hi = min(max_v, rsum)
        for v in range(hi, lo - 1, -1):
            if v * v > rsq:
                continue
            for tail in _parts_desc(slots - 1, v, rsum - v, rsq - v * v):
                out_p.append((v,) + tail)
        return out_p

    for entry in p3_data:
        n = entry["n"]
        m1s = xc._minus_one_curves(n)
        c1S = (3,) + (1,) * n
        g0_curves: list[tuple[int, ...]] = []
        for q in (0, 1):
            if (n, q) not in dmax_tbl:
                continue
            for d in range(1, dmax_tbl[(n, q)] + 1):
                for part in _parts_desc(n, d, 3 * d - q - 2, d * d - q):
                    if any(xc._dp_dot((d,) + part, e) < 0 for e in m1s):
                        continue
                    for perm in sorted(set(itertools.permutations(part))):
                        g0_curves.append((d,) + perm)

        for root in entry["roots"]:
            c = tuple(root["c"])
            for opt_key in ("A_pass", "B_pass"):
                for w in root[opt_key]:
                    N = tuple(w["N"])
                    LS = tuple(w["l"])
                    KS = xc._dp_lin((1, c1S), (1, N))
                    KKS, KSS = xc._dp_dot(KS, KS), xc._dp_dot(KS, N)
                    LLS, LSS, SSS = xc._dp_dot(LS, LS), xc._dp_dot(LS, N), xc._dp_dot(N, N)
                    beta0 = xc._dp_lin((1, KS), (1, LS), (-1, N))
                    CH = xc._dp_lin((3, KS), (2, LS), (-3, N))
                    n_E6_tot = int(xc._dp_dot(KS, beta0))
                    G_HH = Fr(4, 5) * KKS - Fr(12, 5) * KSS - Fr(4, 5) * LLS + Fr(2, 5) * LSS + Fr(6, 5) * SSS
                    G_HM = G_HH + Fr(1, 5) * KSS
                    G_MM = G_HM + Fr(6, 5) * KKS - Fr(4, 5) * KSS
                    chi10_H = Fr(1, 5) * KSS
                    chi10_M = Fr(6, 5) * KKS - Fr(4, 5) * KSS
                    Lam_H = xc._dp_lin((Fr(2, 5), LS), (Fr(2, 5), N), (Fr(-2, 5), KS))
                    Lam_M = xc._dp_lin((Fr(2, 5), LS), (Fr(2, 5), N))
                    is_n_zero = all(x == 0 for x in N)

                    for curve_list, is_m1 in ((m1s, True), (g0_curves, False)):
                        for C1 in curve_list:
                            if abs(xc._dp_dot(c, C1)) != 1:
                                continue
                            c1_t10 = int(xc._dp_dot(C1, KS))
                            if c1_t10 < 1:
                                continue
                            C2 = xc._dp_lin((1, CH), (-1, C1))
                            if any(xc._dp_dot(C2, e) < 0 for e in m1s):
                                continue
                            c1_b0 = int(xc._dp_dot(C1, beta0))
                            n_I6 = int(xc._dp_dot(C1, C2))
                            chiH1_H = xc._dp_dot(Lam_H, C1)
                            chiH2_H = xc._dp_dot(Lam_H, C2)
                            a_c1_sq = -chiH1_H + Fr(6, 5) * n_I6
                            lamM_c1 = xc._dp_dot(Lam_M, C1)
                            lamM_c2 = xc._dp_dot(Lam_M, C2)
                            for ne6 in range(0, min(c1_t10, c1_b0) + 1):
                                chiH1_M = lamM_c1 - Fr(ne6)
                                chiH2_M = lamM_c2 - Fr(n_E6_tot - ne6)
                                if is_n_zero:
                                    det2 = chi10_M * (-a_c1_sq) - Fr(3, 5) * ne6 * chiH1_M
                                    xM = Fr(3) * (-a_c1_sq) / det2
                                    alp = -Fr(3) * chiH1_M / det2
                                    chi_5M = G_MM * xM + (-chiH1_M) * alp
                                    if chi_5M != 3:
                                        continue
                                    g4_sq = xM * xM * G_MM + 2 * xM * alp * (-chiH1_M) + alp * alp * a_c1_sq
                                    buckets["dp8_q0_clean" if (n == 8 and not is_m1) else "n0_dp2_dp7_clean"].append(
                                        g4_sq.denominator
                                    )
                                else:
                                    m00, m01, m02 = chi10_H, chi10_M, Fr(3, 5) * ne6
                                    m10, m11, m12 = chiH1_H, chiH1_M, -a_c1_sq
                                    m20, m21, m22 = chiH2_H, chiH2_M, Fr(6, 5) * n_I6
                                    c00 = m11 * m22 - m12 * m21
                                    c01 = -(m10 * m22 - m12 * m20)
                                    c02 = m10 * m21 - m11 * m20
                                    det = m00 * c00 + m01 * c01 + m02 * c02
                                    xH = Fr(3) * c00 / det
                                    xM = Fr(3) * c01 / det
                                    alp = Fr(3) * c02 / det
                                    chi_5M = G_HM * xH + G_MM * xM - chiH1_M * alp
                                    if chi_5M != 3:
                                        continue
                                    g4_sq = (
                                        xH * (G_HH * xH + G_HM * xM - chiH1_H * alp)
                                        + xM * (G_HM * xH + G_MM * xM - chiH1_M * alp)
                                        + alp * (-chiH1_H * xH - chiH1_M * xM + a_c1_sq * alp)
                                    )
                                    buckets["n_nz_clean"].append(g4_sq.denominator)
    assert sum(len(v) for v in buckets.values()) == 4254
    return buckets


def verify_pdf_arial_only(pdf_path: Path) -> tuple[bool, list[str]]:
    """Verify via pdffonts that PDF embeds ONLY TrueType Arial fonts (zero DejaVu/Type3/CM)."""
    pdffonts = shutil.which("pdffonts")
    if not pdffonts:
        raise FileNotFoundError("pdffonts executable not found on PATH")
    out = subprocess.check_output([pdffonts, str(pdf_path)], text=True)
    lines = [ln for ln in out.splitlines() if ln.strip()]
    if len(lines) < 3:
        return False, []
    fonts: list[str] = []
    ok = True
    for ln in lines[2:]:
        parts = ln.split()
        if not parts:
            continue
        fname = parts[0]
        ftype = parts[1] if len(parts) > 1 else ""
        fonts.append(f"{fname} ({ftype})")
        if "arial" not in fname.lower():
            ok = False
        if "type 3" in ln.lower() or "dejavu" in fname.lower():
            ok = False
    return (ok and len(fonts) > 0), fonts


def build_figure(lane_dir: Path | None = None) -> dict[str, Any]:
    ldir = lane_dir if lane_dir is not None else LANE_DIR
    g2 = _load_json(ldir / "results" / "g2_base_family.json")
    g3 = _load_json(ldir / "results" / "g3_fourfold_flux_rank.json")
    g4 = _load_json(ldir / "results" / "g4_quantization_tadpole.json")
    buckets = _collect_4254_clean_denominators(ldir)

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.unicode_minus": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.edgecolor": "#334155",
            "axes.linewidth": 0.9,
            "xtick.color": "#1E293B",
            "ytick.color": "#1E293B",
            "text.color": "#0F172A",
        }
    )

    NAVY = "#0072B2"
    VERM = "#D55E00"
    GREEN = "#009E73"
    ORANGE = "#E69F00"
    SKY = "#56B4E9"
    SLATE = "#475569"

    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.4), dpi=300)
    fig.patch.set_facecolor("white")
    plt.subplots_adjust(left=0.07, right=0.97, top=0.90, bottom=0.08, wspace=0.26, hspace=0.36)

    fig.suptitle(
        "Wave 25 C1b: Non-Toric SU(5) x Z2 F-Theory Escape Audit (8 Smooth Bases + 14,698 dP2-dP8 Systems)",
        fontsize=13.5,
        fontweight="bold",
        y=0.965,
    )
    fig.text(
        0.5,
        0.932,
        "B4 clears B2 divisorial base locus (0 fixed); symbolic proof bounds flat vertical rank <= 2 for arbitrary h11(B); 0/4,254 chirality-clean (0/14,698 screened) quantize",
        ha="center",
        fontsize=9.3,
        color=SLATE,
    )

    short_labels = ["B0\nP3 cub.", "B1\nP3 qrt.", "B2\nQ3 qrt.", "B3\nBl B0", "B4*\nP1xP2", "B5\ndP3", "B6\ndP4", "B7*\nOpt B"]
    x = np.arange(len(short_labels))

    # --- Panel (a): Universal Rank-2 Collapse (h22_vert_rank vs constraint_rank) ---
    ax = axes[0, 0]
    h22_rk = [row["h22_vert_rank"] for row in g3["fourfold_bases"]]
    con_rk = [row["constraint_rank"] for row in g3["fourfold_bases"]]
    w = 0.37
    bars1 = ax.bar(x - w / 2, h22_rk, width=w, color=NAVY, label="dim H22_vert(Y4)")
    bars2 = ax.bar(x + w / 2, con_rk, width=w, color=SKY, label="Constraint rank (transv. + SU(5))")
    for i in range(len(x)):
        ax.text(x[i], h22_rk[i] + 0.7, "gap=2", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color=VERM)
    ax.set_xticks(x)
    ax.set_xticklabels(short_labels, fontsize=8.2)
    ax.set_ylabel("Subspace dimension", fontsize=9.5, fontweight="bold")
    ax.set_ylim(0, 34)
    ax.set_title("(a) Universal Rank-2 Vertical Flux Collapse (All 8 Bases)", fontsize=10.5, fontweight="bold", loc="left", pad=8)
    ax.grid(axis="y", linestyle="--", alpha=0.35, color="#94A3B8")
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=8.0, loc="upper left")
    ax.text(
        0.02,
        0.72,
        "Symbolic proof over Q[K,L,S]/(K^2 S - K L S):\nrank(V/C) <= 2 for ANY smooth base B of arbitrary h11(B)\n(non-flat jump = 3 via extra mode e2*e3)",
        transform=ax.transAxes,
        fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8FAFC", edgecolor=NAVY, linewidth=0.8),
    )

    # --- Panel (b): Exact Algebraic G4^2 Denominators & Option-A 1747 - 312n Law ---
    ax = axes[0, 1]
    g4_denoms = [Fr(row["G4_squared_algebraic"]).denominator for row in g4["quantization_audits"]]
    nd3_denoms = [Fr(row["n_D3_without_hypercharge"]).denominator for row in g4["quantization_audits"]]
    bar_colors = [NAVY, NAVY, NAVY, NAVY, GREEN, ORANGE, ORANGE, VERM]
    ax.bar(x, g4_denoms, width=0.58, color=bar_colors, edgecolor="#1E293B", linewidth=0.6)
    ax.axhline(20, color=VERM, linestyle="--", linewidth=1.3, label="Hypercharge denom ceiling (<= 20)")
    for i, (gd, nd) in enumerate(zip(g4_denoms, nd3_denoms)):
        lbl = f"{gd}\n(nD3:/{nd})"
        ax.text(x[i], gd * 1.13, lbl, ha="center", va="bottom", fontsize=7.2, color="#0F172A")
    ax.set_yscale("log")
    ax.set_ylim(4, 22000)
    ax.set_xticks(x)
    ax.set_xticklabels(short_labels, fontsize=8.2)
    ax.set_ylabel("Reduced denominator of G4^2 (log scale)", fontsize=9.5, fontweight="bold")
    ax.set_title("(b) Exact Algebraic G4^2 & Tadpole Denominators (B0-B7)", fontsize=10.5, fontweight="bold", loc="left", pad=8)
    ax.grid(axis="y", linestyle="--", alpha=0.35, color="#94A3B8")
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=8.0, loc="upper right")
    ax.text(
        0.02,
        0.82,
        "Option-A N=-h law: G4^2(dPn) = 2340 / (1747 - 312n)\nB0-B4: 2340/1123 | B5: 2340/811 | B6: 2340/499 | B7: 360/77",
        transform=ax.transAxes,
        fontsize=7.5,
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#FFF7ED", edgecolor=ORANGE, linewidth=0.8),
    )

    # --- Panel (c): Complete 4,254 Chirality-Clean (14,698 Screened) dP2-dP8 Denominator Distribution ---
    ax = axes[1, 0]
    bins = np.logspace(np.log10(2.4), np.log10(350000), 28)
    ax.hist(
        [buckets["n_nz_clean"], buckets["n0_dp2_dp7_clean"], buckets["dp8_q0_clean"]],
        bins=bins,
        stacked=True,
        color=[NAVY, ORANGE, GREEN],
        alpha=0.88,
        edgecolor="white",
        linewidth=0.4,
        label=[
            f"N != 0 clean dP2-dP7 (n={len(buckets['n_nz_clean'])}, min=5)",
            f"N = 0 clean dP2-dP7/dP8(-1) (n={len(buckets['n0_dp2_dp7_clean'])}, min=13)",
            f"N = 0 clean dP8 q=0 (n={len(buckets['dp8_q0_clean'])}, all 25/3)",
        ],
    )
    ax.axvline(20, color=VERM, linestyle="--", linewidth=1.4, label="Hypercharge denom ceiling (<= 20)")
    ax.set_ylim(0, 1420)
    ax.annotate(
        "dP8 q=0: 1,152 clean splits\nall G4^2 = 25/3 (denom 3 !| 5)\ndP6 Opt B: 24/5 fails mod 4 & 5",
        xy=(3.1, 1140),
        xytext=(55, 920),
        fontsize=7.4,
        fontweight="bold",
        color=VERM,
        arrowprops=dict(arrowstyle="->", color=VERM, lw=1.1, connectionstyle="arc3,rad=-0.12"),
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#FEF2F2", edgecolor=VERM, linewidth=0.8),
    )
    ax.set_xscale("log")
    ax.set_xlabel("Reduced denominator of algebraic G4^2 (log scale)", fontsize=9.5, fontweight="bold")
    ax.set_ylabel("Chirality-clean splits", fontsize=9.5, fontweight="bold")
    ax.set_title("(c) Complete dP2-dP8 Scan (0 / 4,254 Clean; 14,698 Screened)", fontsize=10.2, fontweight="bold", loc="left", pad=8)
    ax.grid(axis="y", linestyle="--", alpha=0.35, color="#94A3B8")
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=7.2, loc="upper right")

    # --- Panel (d): Crisp Structured Scorecard Across All 8 Bases + Bounded Open Cosets ---
    ax = axes[1, 1]
    ax.axis("off")
    ax.set_title("(d) Base-Locus Escape, Parity Gap & Bounded Open Cosets", fontsize=10.2, fontweight="bold", loc="left", pad=8)

    col_labels = ["Base", "h11/img", "Fixed", "chi/24", "c2^2%8", "Coset (m_max)"]
    table_rows = []
    for b2, b3, b4 in zip(g2["bases"], g3["fourfold_bases"], g4["quantization_audits"]):
        short_id = b2["base_id"].split("_")[0]
        if short_id == "B4":
            short_id = "B4*"
        elif short_id == "B7":
            short_id = "B7*"
        fix_str = "0 (CLEAR)" if b2["fixed_base_component_count"] == 0 else str(b2["fixed_base_component_count"])
        mod1 = b2["krypton_9305_mod1_residue"]
        mod1_str = "0 (INT)" if mod1 == "0" else mod1
        c2m8 = str(b3["c2_sq_mod_8_krypton_9514"])
        coset_str = f"{b4['bounded_coset_residue']} (m<={b4['bounded_coset_m_max']})"
        table_rows.append([short_id, f"{b2['h11_B']}/{b2['img_rank_S']}", fix_str, mod1_str, c2m8, coset_str])

    tbl = ax.table(
        cellText=table_rows,
        colLabels=col_labels,
        colWidths=[0.10, 0.13, 0.17, 0.12, 0.11, 0.37],
        cellLoc="center",
        loc="upper center",
        bbox=[0.0, 0.24, 1.0, 0.74],
    )
    tbl.auto_set_font_size(False)
    tbl.set_fontsize(8.0)
    for (r, c), cell in tbl.get_celld().items():
        cell.set_edgecolor("#CBD5E1")
        cell.set_linewidth(0.6)
        if r == 0:
            cell.set_facecolor("#1E293B")
            cell.set_text_props(color="white", fontweight="bold")
        else:
            row_id = table_rows[r - 1][0]
            if row_id == "B4*":
                cell.set_facecolor("#ECFDF5")
                if c in (0, 2):
                    cell.set_text_props(color="#065F46", fontweight="bold")
            elif row_id == "B7*":
                cell.set_facecolor("#EFF6FF")
                if c in (0, 3):
                    cell.set_text_props(color="#1D4ED8", fontweight="bold")
            else:
                cell.set_facecolor("#FFFFFF" if r % 2 == 1 else "#F8FAFC")

    ax.text(
        0.0,
        0.02,
        "* B4 (P1xP2): 0 forced divisorial fixed components in |gamma0| (escapes C1 B2 obstruction).\n"
        "* B7 (dP4 flat Option B): chi(Y4)/24 = 91 in Z (clears 1/4 shift; odd primes 7,11 remain).\n"
        "* B0-B6: Z-span of divisor products DaDb is even; c2^2=2(mod 8) forces odd H^4(Y4,Z) class.\n"
        "* Open frontier: bounded mixed-flux cosets P cap (Lambda - c2/2 - G0) (krypton #9534/#9586).",
        transform=ax.transAxes,
        fontsize=7.5,
        va="bottom",
        color="#1E293B",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8FAFC", edgecolor="#94A3B8", linewidth=0.8),
    )

    fig_dir = ldir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    png_path = fig_dir / "c1b_nontoric_z2_escape_summary.png"
    pdf_path = fig_dir / "c1b_nontoric_z2_escape_summary.pdf"
    fig.savefig(png_path, dpi=300, metadata={"Software": "Wave25-C1b"})
    fig.savefig(pdf_path, metadata={"CreationDate": None, "ModDate": None, "Producer": "Wave25-C1b"})
    plt.close(fig)

    arial_ok, fonts = verify_pdf_arial_only(pdf_path)
    if not arial_ok:
        raise AssertionError(f"PDF font check failed (must be Arial-only): {fonts}")

    return {
        "png_path": "figures/c1b_nontoric_z2_escape_summary.png",
        "png_sha256": hashlib.sha256(png_path.read_bytes()).hexdigest(),
        "pdf_path": "figures/c1b_nontoric_z2_escape_summary.pdf",
        "pdf_sha256": hashlib.sha256(pdf_path.read_bytes()).hexdigest(),
        "figure_arial_only_pass": arial_ok,
        "pdf_fonts": fonts,
    }


if __name__ == "__main__":
    out = build_figure()
    print(json.dumps(out, indent=2))
