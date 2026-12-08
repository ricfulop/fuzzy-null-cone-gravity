"""Generate or byte-check the evidence and figures from frozen inputs."""
import argparse
from datetime import datetime, timezone
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
import numpy as np
from PIL import Image

from audit import gauge_audit, gauge_factor, matter_audit, spectral_audit
from verdict import GATE, evaluate

TRACK = Path(__file__).resolve().parent
ROOT = TRACK.parent.parent
ARTIFACTS = ROOT / "artifacts" / "wave29-L-lorentzian-frg-spectral-as-sm-2026-12-06"
FREEZE = "50749408e00470eebc49d7e781a36461d29dd7d9"
FROZEN = ("design_gate.json", "verdict.py", "test_gate.py")
WAVE25 = {
    "A5": ("A5_common_cross_channel_cert", "wave25_handoff.json", "a5_verdict"),
    "A1c": ("A1c_wgc_matrix_cert", "wave25_handoff.json", "track_verdict"),
    "A2d": ("A2d_hh_flatspace_b4_corridor", "wave25_handoff.json", "overall_verdict"),
    "A3g": ("A3g_hpsi_allspin_bmax_corridor", "a3g_handoff.json", "overall_verdict"),
}


def run(*args):
    return subprocess.check_output(args, cwd=ROOT)


def exact_git_bytes(path, commit):
    return run("git", "show", f"{commit}:{path.relative_to(ROOT).as_posix()}")


def pinned_inputs():
    assert run("git", "rev-parse", f"{FREEZE}^").decode().strip() == GATE["baseline"]
    frozen = {}
    for name in FROZEN:
        path = TRACK / name
        original = exact_git_bytes(path, FREEZE)
        assert path.read_bytes() == original, f"frozen file changed: {name}"
        frozen[name] = sha256(original).hexdigest()
    baselines = {}
    for label, (suffix, filename, verdict_key) in WAVE25.items():
        path = TRACK.parent / f"wave25_{suffix}" / filename
        original = exact_git_bytes(path, GATE["baseline"])
        assert path.read_bytes() == original
        evidence = json.loads(original)
        assert evidence["link1_full_pass_granted"] is False
        baselines[label] = {
            "file": path.relative_to(ROOT).as_posix(), "sha256": sha256(original).hexdigest(),
            "baseline_result": evidence[verdict_key], "link1_full_pass_granted": False,
        }
    return frozen, baselines


def lean_certificate():
    installed = Path.home() / ".elan" / "bin" / "lean"
    lean = os.environ.get("LEAN") or shutil.which("lean") or str(installed)
    version = run(lean, "--version").decode().strip()
    if "(version 4.36.0," not in version:
        raise RuntimeError(f"Lean 4.36.0 required, found {version}")
    path = TRACK / "Certificate.lean"
    run(lean, str(path))
    source = path.read_text()
    assert [line for line in source.splitlines() if line.startswith("import ")] == ["import Init"]
    for token in ("Classical.choice", "native_decide", "sorry", "admit", "axiom "):
        assert token not in source
    table = (
        ("positiveCutLowerBound", "pole ≤ pole + tail", "pole + tail ≤ pole"),
        ("gaugePositiveAtZero", "10*0 + 15 > 0", "10*0 + 15 < 0"),
        ("gaugeNegativeAtTwo", "10*2 + 15 < 0", "10*2 + 15 > 0"),
        ("gaugeRootLeft", "+ 15000000 > 0", "+ 15000000 < 0"),
        ("gaugeRootRight", "+ 15000000 < 0", "+ 15000000 > 0"),
        ("knorrPower", "+ 96 - 3 > 0", "+ 96 - 3 < 0"),
        ("fehreFitMomentDiverges", "(104 : Int) - 200 > -200", "(104 : Int) - 200 < -200"),
        ("fehreFlowMomentDiverges", "(96 : Int) - 200 > -200", "(96 : Int) - 200 < -200"),
    )
    lines = source.splitlines(keepends=True)
    with TemporaryDirectory() as tmp:
        before = Path(tmp) / "Control.lean"
        before.write_text(source)
        run(lean, str(before))
        for name, old, new in table:
            index, = (i for i, line in enumerate(lines) if line.startswith(f"theorem {name} "))
            if name == "positiveCutLowerBound":
                index += 1
            assert old in lines[index]
            changed = lines[:]
            changed[index] = changed[index].replace(old, new)
            target = Path(tmp) / "Mutation.lean"
            target.write_text("".join(changed))
            proof = subprocess.run([lean, str(target)], capture_output=True, text=True, check=False)
            assert proof.returncode != 0 and f":{index+1}:" in proof.stdout and "error:" in proof.stdout
    return {"lean_version": "4.36.0", "imports": ["Init"], "forbidden_tokens": 0,
            "rejected_kernel_mutations": [name for name, _, _ in table]}


def arial():
    requested = os.environ.get("ARIAL_TTF")
    if requested:
        path = Path(requested)
    else:
        path = Path("/System/Library/Fonts/Supplemental/Arial.ttf")
        if not path.exists():
            path = Path(font_manager.findfont("Arial", fallback_to_default=False))
    font_manager.fontManager.addfont(path)
    assert font_manager.FontProperties(fname=path).get_name() == "Arial"
    return font_manager.FontProperties(fname=path)


def make_figure(destination, evidence):
    arial_font = arial()
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 8, "pdf.fonttype": 42, "axes.spines.top": False,
        "axes.spines.right": False, "axes.labelcolor": "#232a34", "axes.unicode_minus": True,
        "axes.linewidth": 0.65, "legend.fontsize": 7, "path.simplify": False,
    })
    fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(7.2, 4.9), layout="constrained")
    navy, gold, green = "#17608b", "#b05016", "#24745f"
    spectral = evidence["spectral"]
    k = spectral["Knorr_2606_18343"]
    ax1.loglog(k["omega"], k["continuum"], color=navy, label="Knorr, β = −1")
    ax1.scatter([float(w) for w in k["beta_2_continuum"]],
                [v for v in k["beta_2_continuum"].values()], color=gold, marker="x",
                label="Knorr, β = 2")
    # A signed axis retains the negative samples.
    ax1.set_yscale("symlog", linthresh=0.01)
    ax1.axhline(0, color="#818995", lw=0.7)
    ax1.set(xlabel="Frequency / Planck mass", ylabel="Spin-2 continuum (Planck units)")
    ax1.legend(loc="lower left", frameon=True)

    f = spectral["Fehre_2111_13232"]
    b = spectral["Bonanno_2102_02217"]
    ax2.loglog(f["cutoffs"], f["published_eq45_moment_with_pole"], "o-", color=green, label="Fehre fit")
    ax2.loglog(b["cutoffs"], b["F1_F2_rounded_table_moments_with_pole"]["fluctuation"],
               "s--", color=gold, label="Bonanno fluctuation")
    ax2.loglog([v["cutoff"] for v in k["finite_cutoff_moments"]],
               [v["moment_with_pole"] for v in k["finite_cutoff_moments"]], "^-.", color=navy, label="Knorr, β = −1")
    ax2.set(xlabel="Frequency cutoff / Planck mass", ylabel="Spectral weight including pole")
    ax2.legend(loc="upper left", frameon=True)

    gauges = np.linspace(-1.2, 2.1, 140)
    for scale, name, color, dash in [(1/6, "Litim", navy, "-"), (1/2, "Exponential", gold, "--")]:
        ax3.plot(gauges, [scale*gauge_factor(b)/np.pi for b in gauges], dash, color=color, label=name)
    ax3.axvline(evidence["gauge"]["lambda_zero_exact_root"], color="#818995", lw=0.7)
    ax3.axhline(0, color="#818995", lw=0.7)
    ax3.set(xlabel="Gravitational gauge parameter β", ylabel="Gauge-flow coefficient f(g) / G")
    ax3.legend(loc="lower left", frameon=True)

    for order, color, dash in (("2", gold, "--"), ("3", navy, "-")):
        curve = evidence["matter"]["SM_controls"]["requested"][order]["curve"]
        ax4.plot(curve["log10_GeV"], curve["quartic"], dash, color=color, label=f"{order} loops")
    ax4.axhline(0, color="#818995", lw=0.7)
    ax4.set(xlabel="log10(energy / GeV)", ylabel="Running Higgs quartic λ")
    ax4.legend(loc="upper right", frameon=True)

    for i, ax in enumerate((ax1, ax2, ax3, ax4)):
        ax.text(.98, (.97, .80, .97, .75)[i], "abcd"[i], transform=ax.transAxes, ha="right", va="top")
    # Ensure all text, including log-format tick labels, uses plain Arial.
    for ax in (ax1, ax2):
        ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax2.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax1.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    for label in fig.findobj(matplotlib.text.Text):
        size = label.get_fontsize()
        label.set_fontproperties(arial_font)
        label.set_fontsize(size)

    pdf = destination / "audit.pdf"
    png = destination / "audit.png"
    epoch = datetime(2000, 1, 1, tzinfo=timezone.utc)
    fig.savefig(pdf, metadata={"CreationDate": epoch, "ModDate": epoch})
    fig.savefig(png, dpi=300, pil_kwargs={"compress_level": 5})
    plt.close(fig)
    with Image.open(png) as raster:
        assert all(abs(dpi-300) < 0.01 for dpi in raster.info["dpi"])
    fonts = run("pdffonts", str(pdf)).decode().splitlines()[2:]
    assert fonts and all("ArialMT" in line and "yes yes" in " ".join(line.split()) for line in fonts), fonts
    return [line.split()[0].split("+")[-1] for line in fonts]


def generate(destination):
    frozen, baselines = pinned_inputs()
    packet = {"fabricated_proxy_spectrum_used": False, "microscopic_model": None}
    evidence = {
        "decision": evaluate(packet), "fabricated_proxy_spectrum_used": False,
        "baseline_commit": GATE["baseline"], "frozen_commit": FREEZE, "frozen_sha256": frozen,
        "spectral": spectral_audit(), "gauge": gauge_audit(), "matter": matter_audit(),
        "Wave25_link1": {
            "status": "BLOCKED_MISSING_SAME_MODEL_MATCHED_AMPLITUDES",
            "baseline_handoffs": baselines, "coefficient_packet": None, "scored_margins": None,
        },
        "compute": {"tracked_runs": 0, "remote_cost_usd": 0, "local_cpu_threads": 1},
        "lean": lean_certificate(),
    }
    evidence["pdf_fonts"] = make_figure(destination, evidence)
    (destination / "results.json").write_text(
        json.dumps(evidence, sort_keys=True, indent=2, allow_nan=False) + "\n"
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.check:
        with TemporaryDirectory() as tmp:
            candidate = Path(tmp)
            generate(candidate)
            for name in ("results.json", "audit.pdf", "audit.png"):
                assert (candidate / name).read_bytes() == (ARTIFACTS / name).read_bytes(), name
        print("Byte-identical JSON and figures. Frozen inputs and Lean mutations verified.")
    else:
        ARTIFACTS.mkdir(parents=True, exist_ok=True)
        generate(ARTIFACTS)


if __name__ == "__main__":
    main()
