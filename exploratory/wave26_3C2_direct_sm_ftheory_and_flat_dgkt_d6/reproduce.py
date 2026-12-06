"""Regenerate the exact audit and figures, or check their bytes in place."""

import argparse
import io
import json
import os
from pathlib import Path
import re
import shutil
import sys
import subprocess
import tempfile

from dgkt import run as d6_rows
from ftheory import run as fourfold_rows
from verdict import DESIGN, grade

HERE = Path(__file__).resolve().parent


def anomaly_sums():
    # Five SM representations per family in left-handed conventions.
    # (3-color dimension, weak dimension, 6Y, cubic SU3 sign, matter parity)
    reps = [(3, 2, 1, 1, 1), (3, 1, -4, -1, 1), (3, 1, 2, -1, 1),
            (1, 2, -3, 0, 1), (1, 1, 6, 0, 1)]
    return {
        "SU3_cubed": 3*sum(w*s for c, w, q, s, z in reps),
        "SU3_squared_6Y": 3*sum(w*q for c, w, q, s, z in reps if c == 3),
        "SU2_squared_6Y": 3*sum(c*q for c, w, q, s, z in reps if w == 2),
        "6Y_cubed": 3*sum(c*w*q**3 for c, w, q, s, z in reps),
        "gravity_6Y": 3*sum(c*w*q for c, w, q, s, z in reps),
        "SU2_Witten_doublets": 3*sum(c for c, w, q, s, z in reps if w == 2),
        "SU3_squared_Z2": 3*sum(w*z for c, w, q, s, z in reps if c == 3),
        "SU2_squared_Z2": 3*sum(c*z for c, w, q, s, z in reps if w == 2),
        "6Y_squared_Z2_charge_sum": 3*sum(c*w*q*q*z for c, w, q, s, z in reps),
        "6Y_Z2_squared_charge_sum": 3*sum(c*w*q*z*z for c, w, q, s, z in reps),
    }


def certificate():
    configured = os.environ.get("LEAN_BIN") or shutil.which("lean")
    local = Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
    lean = configured or str(local)
    version = subprocess.check_output([lean, "--version"], text=True).strip()
    if not version.startswith("Lean (version 4.36.0,"):
        raise RuntimeError(f"Expected Lean 4.36.0, got {version}")
    source = (HERE/"Certificate.lean").read_text()
    assert re.findall(r"^import (\w+)$", source, flags=re.M) == ["Init"]
    assert not re.search(r"\b(sorry|admit|native_decide|Classical\.choice)\b", source)
    baseline = subprocess.run([lean, "-j1", "Certificate.lean"], cwd=HERE, capture_output=True, text=True, check=True)
    output = baseline.stdout + baseline.stderr
    assert not re.search(r"warning:|sorryAx|Classical\.choice|native_decide", output)
    theorems = re.findall(r"^theorem (\w+)", source, flags=re.M)
    assert len(theorems) == output.count("depends on") + output.count("depend on")
    mutations = {
        "m_zero_allowed": ("(hm : m ≠ 0) (hb", "(hm : m = 0) (hb"),
        "first_flat_bound_plus_one": ("36 ≤ n - r - f", "37 ≤ n - r - f"),
        "second_flat_bound_plus_one": ("38 ≤ 52 - r - f", "39 ≤ 52 - r - f"),
        "mansha_color_charge": ("16 : Int) - 48", "16 : Int) - 47"),
        "forste_color_charge": ("-32 : Int) - 32", "-32 : Int) - 31"),
        "printed_shape_wrong_period": ("8 * 3 = -24", "8 * 3 = -23"),
        "calibration_looser_ab": ("(hab : ab < 16)", "(hab : ab < 26)"),
        "degree_zero_allowed": ("(hd : 0 < d)", "(hd : 0 ≤ d)"),
        "wrong_d3_residual": ("24 * 44", "24 * 45"),
    }
    for name, (old, new) in mutations.items():
        assert source.count(old) == 1, name
        mutant = subprocess.run(
            [lean, "-j1", "--stdin"], input=source.replace(old, new),
            cwd=HERE, text=True, capture_output=True,
        )
        assert mutant.returncode != 0 and "error:" in mutant.stdout + mutant.stderr, name
    return {
        "lean_version": "4.36.0", "theorems": len(theorems),
        "warnings": 0, "sorry": 0, "classical_choice": 0, "native_decide": 0,
        "rejected_live_mutations": list(mutations),
    }


def assemble():
    fourfolds = fourfold_rows()
    branes = d6_rows()
    anomalies = anomaly_sums()
    candidates = []

    def row(data, lane, basis, records):
        assert set(records) == set(DESIGN["required"][lane])
        candidates.append({
            "id": data["id"], "lane": lane, "scope": basis,
            "gates": {key: {"state": state, "evidence": memo}
                      for key, (state, memo) in records.items()},
        })

    for data in fourfolds:
        assert data["d3"] == str(data["published_d3"])
        assert data["shifted_pairs_integrally_with_products"]
        assert data["shifted_pairs_integrally_with_matter_surfaces"]
        assert data["wu_products_and_shift"]
        assert data["linear_flux_constraints"] == ["0"] * 6
        row(data, "A", "P3 direct matter-parity top with the reconstructed vertical flux and tree-level flux EFT", {
            "same_geometry": ("PASS", "Published P3 top, ambient intersection reconstruction"),
            "three_families": ("PASS", "Nine chiral intersections of the transverse solution"),
            "anomalies": ("PASS", "Continuous, Witten and mixed non-Abelian matter parity tests"),
            "d3_tadpole": ("PASS", "Integral positive residual available to D3 sources"),
            "shifted_integral_flux": ("OPEN", "Integral pairings, but primitive lattice embedding missing"),
            "vectorlike_spectrum": ("OPEN", "Conditional curve bounds, actual sheaf cohomology unknown"),
            "flux_supersymmetry": ("OPEN", "F-theory transversality and FI pass, full finite-volume primitivity open"),
            "complex_structure_and_axiodilaton": ("FAIL", "Vertical flux superpotential vanishes identically across the top-preserving family"),
            "kahler_stabilization": ("FAIL", "Tree-level scaling is flat and smooth fluxless vertical M5 divisor index is negative"),
        })
    for data in branes:
        assert data["bulk_residual"] == [0, 0, 0, 0]
        row(data, "B", "Unchanged published AAA fractional stack list plus flat supersymmetric DGKT-type flux", {
            "same_orientifold": ("PASS", "D6 stencil is on flat discrete-torsion Z2 x Z2 AAA; flux ansatz tested there"),
            "three_families": ("OPEN", "Referenced three-family Pati–Salam branch, massive SM vacuum missing"),
            "hypercharge_and_anomalies": ("OPEN", "SM Higgs branch and anomaly matching in a massive vacuum missing"),
            "freed_witten_and_worldvolume": ("OPEN", "Bulk FW linear constraints computed; integral twisted and massive worldvolume data missing"),
            "rr_bulk_and_twisted_tadpoles": ("FAIL", "Fixed stencil saturates bulk charge, forcing forbidden vanishing bulk H at F0 nonzero"),
            "k_theory": ("OPEN", "No flux-corrected fractional probe certification"),
            "closed_saxions_and_physical_axions": ("FAIL", "Geometric tree-level axion rank bound leaves physical flat directions"),
            "projected_open_and_mixed_hessian": ("OPEN", "No massive solution at which to evaluate"),
            "weak_coupling_large_volume": ("OPEN", "Candidate-specific scaling family missing"),
            "scale_separation_ads": ("OPEN", "Bulk tadpole obstruction precedes any KK spectrum"),
        })
    return {
        "ftheory": fourfolds, "d6": branes, "anomalies": anomalies,
        "m5_arithmetic_indices_d1_to_d5": [-2*d*d for d in range(1, 6)],
        "candidates": candidates, **grade(candidates),
        "verification": certificate(),
        "remote_spend_usd": 0, "tracked_cloud_runs": 0,
    }


def figures(data):
    import matplotlib as mpl
    mpl.use("Agg")
    # On macOS these system-wide discovery tools can repeatedly index all
    # fonts. Matplotlib also scans the standard font directories directly.
    old_path = os.environ.get("PATH", "")
    if sys.platform == "darwin":
        os.environ["PATH"] = ""
    try:
        from matplotlib import font_manager
    finally:
        os.environ["PATH"] = old_path
    from matplotlib import pyplot as plt
    from matplotlib.ticker import MaxNLocator

    font_manager.findfont("Arial", fallback_to_default=False)
    mpl.rcParams.update({
        "font.family": "Arial", "font.size": 8, "axes.spines.top": False,
        "axes.spines.right": False, "axes.labelcolor": "#213547",
        "text.color": "#213547", "xtick.color": "#213547", "ytick.color": "#213547",
        "pdf.fonttype": 42, "axes.formatter.use_mathtext": False,
    })
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.1, 2.6), layout="constrained")
    top = data["ftheory"][:5]
    y = list(range(5))
    charges = [int(row["d3"]) for row in top]
    left.scatter(charges, y, color="#175578", s=26)
    for position, charge in zip(y, charges, strict=True):
        left.text(charge + 0.5, position, str(charge), va="center")
    left.set_yticks(y, [" / ".join(map(str, row["classes"])) for row in top])
    left.set_ylim(4.5, -0.5)
    left.set_xlim(29, 47)
    left.set_xticks([30, 35, 40, 45])
    left.set_xlabel("Residual D3 charge (brane units)")
    left.set_ylabel("First top divisor degrees")
    left.text(0, 1.03, "a   Matter-parity tops", transform=left.transAxes, weight="bold")
    counts = [row["rr_axions_flat_min_one_flux_direction"] for row in data["d6"]]
    right.barh([0, 1], counts, height=0.36, color="#9B512D")
    for i, count in enumerate(counts):
        right.text(count + 1, i, str(count), va="center")
    right.set_xlim(0, 52)
    right.set_yticks([0, 1], ["Mansha et al.", "Förste–Zavala"])
    right.set_ylim(1.5, -0.5)
    right.set_xlabel("Remaining RR axions (lower bound)")
    right.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=5))
    right.text(0, 1.03, "b   Geometric tree-level EFT", transform=right.transAxes, weight="bold")
    out = {}
    for ext in ("png", "pdf"):
        buffer = io.BytesIO()
        metadata = {"CreationDate": None, "ModDate": None} if ext == "pdf" else {}
        fig.savefig(buffer, format=ext, dpi=300, metadata=metadata)
        out[f"summary.{ext}"] = buffer.getvalue()
    plt.close(fig)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    data = assemble()
    # Keep the plotting cache inside the deliverable directory and remove it
    # after rendering, including during a read-and-compare replay.
    with tempfile.TemporaryDirectory(dir=HERE) as cache:
        os.environ["MPLCONFIGDIR"] = cache
        outputs = figures(data)
    outputs["results.json"] = (json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()
    for name, contents in outputs.items():
        path = HERE/name
        if args.check:
            if path.read_bytes() != contents:
                raise SystemExit(f"Mismatch: {name}")
        else:
            path.write_bytes(contents)
    print(f"{'Checked' if args.check else 'Wrote'} {len(outputs)} deterministic outputs")
    print(f'{data["verdict"]}: {len(data["candidates"])} rows, Link 4 {data["link4_day0"]}')


if __name__ == "__main__":
    main()
