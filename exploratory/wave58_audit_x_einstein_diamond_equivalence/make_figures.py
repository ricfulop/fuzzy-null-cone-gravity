"""Generate 2 Arial-only zero-raster vector figures (PDF/SVG + 300-dpi PNG) and manifest.

Zero imports from exploratory/wave58_einstein_diamond_equivalence_relational/.
"""

from hashlib import sha256
import json
import math
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

for _env in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_env] = "1"

ROOT = Path(__file__).resolve().parent


def _sha256(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def build_figures():
    with TemporaryDirectory(prefix="w58_audit_mpl_") as tmp:
        os.environ["MPLCONFIGDIR"] = tmp
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib import font_manager

        mac_arial = Path("/System/Library/Fonts/Supplemental/Arial.ttf")
        if mac_arial.is_file():
            font_manager.fontManager.addfont(str(mac_arial))
        matplotlib.rcParams.update(
            {
                "font.family": "Arial",
                "font.sans-serif": ["Arial"],
                "font.size": 8.5,
                "axes.titlesize": 9.0,
                "axes.labelsize": 8.5,
                "xtick.labelsize": 7.8,
                "ytick.labelsize": 7.8,
                "legend.fontsize": 7.2,
                "pdf.fonttype": 42,
                "svg.fonttype": "none",
                "svg.hashsalt": "wave58auditx",
                "axes.spines.top": False,
                "axes.spines.right": False,
                "axes.unicode_minus": False,
                "legend.frameon": False,
                "mathtext.default": "regular",
            }
        )
        font_manager.findfont("Arial", fallback_to_default=False)

        out_dir = ROOT / "figures"
        out_dir.mkdir(parents=True, exist_ok=True)
        p2 = json.loads((ROOT / "results/probe2_d1_diamond.json").read_text())
        p3 = json.loads((ROOT / "results/probe3_d2_boost.json").read_text())

        def save_all(fig, stem):
            fig.tight_layout(pad=1.0)
            pdf = out_dir / f"{stem}.pdf"
            svg = out_dir / f"{stem}.svg"
            png = out_dir / f"{stem}.png"
            fig.savefig(pdf, metadata={"CreationDate": None, "ModDate": None})
            fig.savefig(svg, metadata={"Date": None})
            svg.write_text("\n".join(ln.rstrip() for ln in svg.read_text().splitlines()) + "\n")
            fig.savefig(png, dpi=300)
            plt.close(fig)

            rows = subprocess.check_output(["pdffonts", str(pdf)], text=True).splitlines()[2:]
            fonts = [r.split()[0].split("+")[-1] for r in rows if r.strip()]
            imgs = subprocess.check_output(["pdfimages", "-list", str(pdf)], text=True).splitlines()[2:]
            return {
                "fonts": fonts,
                "pdf_rasters": sum(1 for r in imgs if r.strip()),
                "svg_rasters": int("<image" in svg.read_text() or "<foreignObject" in svg.read_text()),
                "dpi": 300,
                "sha256": {
                    "pdf": _sha256(pdf),
                    "svg": _sha256(svg),
                    "png": _sha256(png),
                },
            }

        manifest = {}

        # Figure 1: D1 Weyl O(L^4) vs O(L^6) scaling and discrete SU(2)_k slope audit
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 3.05))

        # Left panel: |delta A|_{V4} / A0| vs dimensionless curvature scale x = sqrt(kappa)*L or eps*L
        x_grid = [0.00316227766, 0.01, 0.0316227766, 0.08, 0.12]
        y_static = [(4.0 / 15.0) * (x**2) for x in x_grid]
        y_ds = [(1.0 / 3.0) * (x**2) for x in x_grid]
        aniso_rows = p2["anisotropic_bianchi1_control"]["rows"]
        x_aniso = [math.sqrt(r["kappa_L2"]) for r in aniso_rows]
        y_aniso = [abs(r["fixed_v4_coeff"] * r["kappa_L2"]) for r in aniso_rows]
        kasner_rows = p2["pure_weyl_kasner_vacuum_control"]["rows"]
        x_kas = [r["eps_L"] for r in kasner_rows]
        y_kas = [abs(r["delta_A_fixed_V4_over_A0"]) for r in kasner_rows]

        ax1.loglog(x_grid, y_ds, "--", color="#555555", linewidth=1.0, label="de Sitter O(L^2): 1/3")
        ax1.loglog(x_grid, y_static, ":", color="#0072B2", linewidth=1.1, label="Einstein static O(L^2): 4/15")
        ax1.loglog(x_aniso, y_aniso, "s-", color="#009E73", markersize=4.5, linewidth=1.1, label="Anisotropic Bianchi I: 1/45")
        ax1.loglog(x_kas, y_kas, "o-", color="#D55E00", markersize=5.0, linewidth=1.3, label="Pure-Weyl Kasner O(L^4): E^2/756")
        ax1.annotate(
            "Slope 4.00\n(Weyl enters at O(L^6) in dA)",
            xy=(x_kas[1], y_kas[1]),
            xytext=(0.0034, 8.0e-10),
            arrowprops={"arrowstyle": "->", "color": "#D55E00", "lw": 0.9},
            fontsize=7.2,
            color="#D55E00",
        )
        ax1.set_ylim(2e-11, 2e-1)
        ax1.set_title("A. Fixed-V4 Area Deficit: Ricci vs Pure Weyl")
        ax1.set_xlabel("Dimensionless curvature scale (sqrt(kappa) L or eps L)")
        ax1.set_ylabel("|delta A|_{V4} / A0|")
        ax1.legend(loc="upper left", fontsize=6.9)
        ax1.grid(True, which="major", alpha=0.22, linewidth=0.5)

        # Right panel: Discrete SU(2)_k finite-difference errors vs continuous log slope
        s_rows = p2["discrete_su2_slope"]["rows"]
        ks = [r["k_IH"] for r in s_rows]
        alpha = [r["alpha_entropy_loss"] for r in s_rows]
        fwd = [r["forward_abs_err"] for r in s_rows]
        bwd = [r["backward_abs_err"] for r in s_rows]
        cen = [r["centered_abs_err"] for r in s_rows]

        ax2.loglog(ks, alpha, "o-", color="#0072B2", markersize=4.5, linewidth=1.2, label="Log slope loss alpha ~ k^-1")
        ax2.loglog(ks, fwd, "s--", color="#D55E00", markersize=4.2, linewidth=1.1, label="Forward diff error ~ k^-2")
        ax2.loglog(ks, bwd, "^:", color="#CC79A7", markersize=4.2, linewidth=1.0, label="Backward diff error ~ k^-2")
        ax2.loglog(ks, cen, "d-", color="#009E73", markersize=4.5, linewidth=1.2, label="Centered diff error ~ k^-3")
        ax2.set_title("B. Discrete SU(2)_k Slope vs Continuous Derivative")
        ax2.set_xlabel("Isolated-horizon level k_IH")
        ax2.set_ylabel("Magnitude / absolute slope error")
        ax2.legend(loc="lower left")
        ax2.grid(True, which="major", alpha=0.22, linewidth=0.5)

        manifest["d1_weyl_and_discrete_audit"] = save_all(fig, "d1_weyl_and_discrete_audit")

        # Figure 2: D2 co-dressed cutoff/operator-norm scaling & numerical forensics
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.4, 3.65))

        sweep = p3["stress_b_cutoffs_and_opnorm"]["k_sweep"]
        k_vals = [r["K"] for r in sweep]
        op_full = [r["full_operator_norm"]["codressed_full_opnorm_norm"] for r in sweep]
        ceil_vals = [r["stress_codressed_max_relations"]["radial_ceiling_r_K_minus_2"] for r in sweep]
        ang_vals = [r["stress_codressed_max_relations"]["angular_wall_l3_shape28"] for r in sweep]
        ent4_vals = [r["stress_codressed_max_relations"]["entangled_4branch_stress_spectrum"] for r in sweep]
        sh112_vals = [r["stress_codressed_max_relations"]["high_energy_shape112_j4"] for r in sweep]
        faith_exc = [r["benchmark_max_relations"]["faithful"]["excited"] for r in sweep]
        cod_exc = [r["benchmark_max_relations"]["codressed"]["excited"] for r in sweep]

        ax1.semilogy(k_vals, op_full, "o-", color="#111111", markersize=4.8, linewidth=1.4, label="Full operator norm (~K^2)")
        ax1.semilogy(k_vals, ceil_vals, "v--", color="#D55E00", markersize=4.2, linewidth=1.0, label="Radial ceiling r = K - 2")
        ax1.semilogy(k_vals, ang_vals, "s:", color="#CC79A7", markersize=4.2, linewidth=1.1, label="Angular wall l = 3")
        ax1.semilogy(k_vals, ent4_vals, "^-.", color="#E69F00", markersize=4.2, linewidth=1.0, label="4-branch entangled")
        ax1.semilogy(k_vals, sh112_vals, "d-", color="#56B4E9", markersize=4.5, linewidth=1.1, label="High-energy shape=112")
        ax1.semilogy(k_vals, faith_exc, "x--", color="#0072B2", markersize=4.8, linewidth=1.0, label="Faithful shared (exc)")
        ax1.semilogy(k_vals, cod_exc, "P-", color="#009E73", markersize=5.0, linewidth=1.3, label="Co-dressed bench (exc)")
        ax1.axhline(1e-5, color="#666666", linestyle="--", linewidth=0.8)
        ax1.text(145, 2.5e-5, "1e-5 gate", fontsize=7.0, color="#555555")
        ax1.set_xticks(k_vals)
        ax1.set_ylim(2e-7, 4e10)
        ax1.set_title("A. Co-Dressed Scaling vs Full Operator Norm (A = 2^23)")
        ax1.set_xlabel("Radial basis cutoff K")
        ax1.set_ylabel("Normalized Lorentz residual")
        ax1.legend(loc="upper center", bbox_to_anchor=(0.48, -0.22), ncol=2, fontsize=6.6, columnspacing=0.9)
        ax1.grid(True, which="major", alpha=0.22, linewidth=0.5)

        # Right panel: Area sweep numerical forensics (sinh cancellation & |d_omega|>2 truncation)
        a_rows = p3["stress_a_explicit_signed_q"]["q_deformed_truncation_audit"]["area_sweep_sinh_and_truncation"]
        a_vals = [r["A"] for r in a_rows]
        sinh_err = [r["sinh_float64_rel_err"] for r in a_rows]
        trunc_err = [abs(r["truncation_understatement_rel"]) for r in a_rows]

        ax2.loglog(a_vals, sinh_err, "o-", color="#D55E00", markersize=4.8, linewidth=1.3, label="PR 150 sinh(h)/h - 1 cancel err")
        ax2.loglog(a_vals, trunc_err, "s--", color="#0072B2", markersize=4.5, linewidth=1.2, label="PR 150 |d_omega|<=2 trunc err")
        ax2.annotate(
            "8.81% float64\ncancellation at 2^27",
            xy=(a_vals[-1], sinh_err[-1]),
            xytext=(2**21.6, 5.5e-3),
            arrowprops={"arrowstyle": "->", "color": "#D55E00", "lw": 0.9},
            fontsize=6.9,
            color="#D55E00",
        )
        ax2.annotate(
            "8.58% understatement at A = 2^23",
            xy=(a_vals[2], trunc_err[2]),
            xytext=(2**19.2, 2.8e-1),
            arrowprops={"arrowstyle": "->", "color": "#0072B2", "lw": 0.9},
            fontsize=6.9,
            color="#0072B2",
        )
        ax2.text(
            2**19.2,
            1.4e-6,
            "q >= 0 projection (shape=4, j=4):\n1.35e-6 -> 1.05e+6 (44.5% q < 0)",
            fontsize=6.7,
            bbox={"boxstyle": "round,pad=0.28", "facecolor": "#F7F7F7", "edgecolor": "#BBBBBB", "linewidth": 0.7},
        )
        ax2.set_title("B. Co-Dressed Numerical & Domain Forensics (K = 128)")
        ax2.set_xlabel("Cavity area A / l_P^2")
        ax2.set_ylabel("Relative error magnitude")
        ax2.set_ylim(5e-7, 1.2)
        ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=1, fontsize=6.9)
        ax2.grid(True, which="major", alpha=0.22, linewidth=0.5)

        manifest["d2_codressed_stress_and_opnorm"] = save_all(fig, "d2_codressed_stress_and_opnorm")

        (ROOT / "results/figures.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
        return manifest


if __name__ == "__main__":
    m = build_figures()
    print("Figures built:", json.dumps(m, indent=2, sort_keys=True))
