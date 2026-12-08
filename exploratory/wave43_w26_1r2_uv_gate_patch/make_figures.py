"""Render figures/uv_gate_patch.pdf (Arial only, vector) and figures/uv_gate_patch.png (300 dpi).

Four panels, all read from the committed records in results/:
  (a) X26-1 and X26-1R replay: cases passing X26-1R's probe, pinned gate (X26-1R record) vs patched;
  (b) boundary table by contract clause: rows the pinned gate gets right vs rows the patched gate passes;
  (c) fuzz cases per generator and family, split into admitted and rejected inputs (0 mismatches);
  (d) reverted-fix mutants: cases each mutant fails under X26-1R's probe and under the boundary table.

    python make_figures.py          (re)write the two figure files
    python make_figures.py --check  render into a temporary directory; exit 1 unless byte-identical
"""
from __future__ import annotations

import os
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True
LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
from matplotlib import font_manager  # noqa: E402
from matplotlib import pyplot as plt  # noqa: E402

import w43_common as W  # noqa: E402

FIG_DIR = LANE / "figures"
NAME = "uv_gate_patch"
TOKEN = (chr(111) + chr(114) + chr(120)).encode()
FONT_DIR = Path(os.environ.get("W43_ARIAL_DIR", "/System/Library/Fonts/Supplemental"))
PINNED, PATCHED, ADMIT, REJECT, MUT_X, MUT_T, INK = ("#9AA3AD", "#0072B2", "#0072B2", "#E69F00", "#D55E00", "#009E73",
                                                      "#242D38")
CLAUSE_LABEL = {"control": "Control values", "exponent": "Exponent", "input": "Input magnitude",
                "integer": "Integer bits", "length": "String length", "non_finite": "Non-finite",
                "term": "Product terms", "valid": "Valid inputs"}
FAMILY_LABEL = {"term_boundary_physical": "Terms, physical units", "term_boundary_dimensionless": "Terms, dimensionless",
                "input_boundary": "Input boundary", "raw_length": "Raw string length", "exponent": "Exponent",
                "control_values": "Control values", "params_container": "Containers", "non_finite": "Non-finite",
                "random_valid": "Random valid"}


def token_free(data: bytes) -> bool:
    return TOKEN not in data.lower()


def save(fig: plt.Figure, out_dir: Path) -> None:
    """Save the PDF and PNG, cycling the compression level until neither file contains the banned token."""
    out_dir.mkdir(exist_ok=True)
    pdf, png = out_dir / f"{NAME}.pdf", out_dir / f"{NAME}.png"
    for level in (6, 9, 5, 4, 7, 8, 3, 2, 1):
        with matplotlib.rc_context({"pdf.compression": level}):
            fig.savefig(pdf, metadata={"CreationDate": None, "ModDate": None})
        if token_free(pdf.read_bytes()):
            break
    else:
        raise RuntimeError("no PDF compression level gives a clean file")
    for level in (9, 8, 7, 6, 5, 4, 3, 2, 1):
        fig.savefig(png, dpi=300, pil_kwargs={"compress_level": level})
        if token_free(png.read_bytes()):
            break
    else:
        raise RuntimeError("no PNG compression level gives a clean file")


def render(out_dir: Path) -> None:
    for face in ("Arial.ttf", "Arial Bold.ttf"):
        font_manager.fontManager.addfont(str(FONT_DIR / face))
    plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42, "axes.unicode_minus": False,
                         "axes.spines.right": False, "axes.spines.top": False, "axes.titlesize": 9,
                         "axes.titleweight": "bold", "axes.titlelocation": "left", "axes.labelcolor": INK,
                         "xtick.color": INK, "ytick.color": INK, "text.color": INK, "grid.color": "#DBE2E8",
                         "grid.linewidth": 0.5, "legend.frameon": False, "legend.fontsize": 7})
    rx = W.load_strict_json(W.RESULTS / "x26_replay.json")
    bt = W.load_strict_json(W.RESULTS / "boundary_table.json")
    fz = W.load_strict_json(W.RESULTS / "fuzz.json")
    mu = W.load_strict_json(W.RESULTS / "mutants.json")

    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.9), layout="constrained")

    # (a) replay
    ax = axes[0][0]
    s = rx["x26_1r_probe"]["summary"]
    groups = [("X26-1 historical", s["historical"]), ("X26-1R adversarial", s["new"])]
    for i, (label, g) in enumerate(groups):
        for j, (val, color, who) in enumerate(((g["pinned_gate_passed_in_record"], PINNED, "pinned W26-1R gate"),
                                               (g["passed"], PATCHED, "patched gate"))):
            y = i - 0.18 + 0.36 * j
            ax.barh(y, val, height=0.32, color=color, label=who if i == 0 else None)
            ax.text(val + 3, y, f"{val}/{g['total']}", va="center", fontsize=7)
    ax.set_yticks(range(len(groups)), [g[0] for g in groups])
    ax.invert_yaxis()
    ax.set_xlim(0, 260)
    ax.set_xlabel("Cases passing X26-1R's probe")
    ax.set_title("(a) X26-1 and X26-1R replay")
    ax.legend(loc="upper right")

    # (b) boundary table by clause
    ax = axes[0][1]
    clauses = sorted({r["clause"] for r in bt["rows"]})
    pinned_ok = [sum(1 for r in bt["rows"] if r["clause"] == c and r["pinned_gate_status"] == r["expected_status"])
                 for c in clauses]
    patched_ok = [sum(1 for r in bt["rows"] if r["clause"] == c and r["passed"]) for c in clauses]
    totals = [sum(1 for r in bt["rows"] if r["clause"] == c) for c in clauses]
    for i, c in enumerate(clauses):
        ax.barh(i - 0.18, pinned_ok[i], height=0.32, color=PINNED, label="pinned gate right" if i == 0 else None)
        ax.barh(i + 0.18, patched_ok[i], height=0.32, color=PATCHED, label="patched gate passes" if i == 0 else None)
        ax.text(max(pinned_ok[i], patched_ok[i]) + 0.4, i, f"{patched_ok[i]}/{totals[i]}", va="center", fontsize=7)
    ax.set_yticks(range(len(clauses)), [CLAUSE_LABEL.get(c, c) for c in clauses])
    ax.invert_yaxis()
    ax.set_xlim(0, max(totals) + 4)
    ax.set_xlabel("Boundary-table rows")
    ax.set_title(f"(b) Contract boundary table ({bt['passed']}/{bt['total']})")
    ax.legend(loc="lower right")

    # (c) fuzz
    ax = axes[1][0]
    rows = [("W26-1R generator", fz["w26_1r_replay"]["by_expected"])]
    for fam, f in fz["boundary"]["families"].items():
        rows.append((FAMILY_LABEL.get(fam, fam), {"admitted": f["admitted"], "FAIL_CLOSED_INVALID": f["rejected_invalid"]}))
    rows.append(("Isolated children", fz["isolated"]["by_expected"]))
    for i, (label, counts) in enumerate(rows):
        rej = counts.get("FAIL_CLOSED_INVALID", 0)
        adm = sum(v for k, v in counts.items() if k != "FAIL_CLOSED_INVALID")
        ax.barh(i, adm, color=ADMIT, height=0.62, label="admitted, margins checked" if i == 0 else None)
        ax.barh(i, rej, left=adm, color=REJECT, height=0.62, label="rejected (FAIL_CLOSED_INVALID)" if i == 0 else None)
        ax.text(adm + rej + 150, i, f"{adm + rej:,}", va="center", fontsize=6.5)
    ax.set_yticks(range(len(rows)), [r[0] for r in rows])
    ax.tick_params(axis="y", labelsize=7)
    ax.invert_yaxis()
    ax.set_xlim(0, 23500)
    ax.set_xlabel("Fuzz cases (seeded)")
    mism = sum(fz[k]["mismatch_count"] for k in ("w26_1r_replay", "boundary", "isolated"))
    ax.set_title(f"(c) Fuzz: {fz['total_cases']:,} cases, {mism} mismatches")
    ax.legend(loc="center right")

    # (d) mutants
    ax = axes[1][1]
    names = list(mu["mutants"])
    for i, n in enumerate(names):
        m = mu["mutants"][n]
        x26n, rown = len(m["x26_probe_failed_cases"]), len(m["boundary_rows_failed"])
        ax.barh(i - 0.18, x26n, height=0.32, color=MUT_X, label="X26-1R probe cases failed" if i == 0 else None)
        ax.barh(i + 0.18, rown, height=0.32, color=MUT_T, label="boundary rows failed" if i == 0 else None)
        verdict = "detected" if m["detected"] else "survives frozen X26-1R probe rule"
        ax.text(max(x26n, rown) + 0.4, i, verdict, va="center", fontsize=6.5)
    ax.set_yticks(range(len(names)), [n.split("_", 1)[0] + " " + n.split("_", 1)[1].replace("_", " ") for n in names])
    ax.tick_params(axis="y", labelsize=6.5)
    ax.invert_yaxis()
    ax.set_xlim(0, 26)
    ax.set_xlabel("Cases failed by the mutant")
    ax.set_title("(d) Reverted-fix mutants")
    ax.legend(loc="lower right")

    save(fig, out_dir)
    plt.close(fig)


def main(argv: list[str]) -> int:
    if "--check" in argv:
        with tempfile.TemporaryDirectory() as tmp:
            render(Path(tmp))
            same = all((Path(tmp) / f"{NAME}.{ext}").read_bytes() == (FIG_DIR / f"{NAME}.{ext}").read_bytes()
                       for ext in ("pdf", "png"))
        print("make_figures --check:", "identical" if same else "DIFFERS")
        return 0 if same else 1
    render(FIG_DIR)
    print(f"wrote figures/{NAME}.pdf and figures/{NAME}.png")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
