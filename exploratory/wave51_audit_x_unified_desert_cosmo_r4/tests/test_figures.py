"""Figure deliverables: check mode, files, fonts, hygiene, input digests, counts and byte determinism."""
import hashlib
import importlib.util
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

from PIL import Image

LANE = Path(__file__).resolve().parents[1]
FIG = LANE / "figures"
ENV = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2",
           PYTHONDONTWRITEBYTECODE="1")


def _module(name):
    spec = importlib.util.spec_from_file_location(f"lane_test_figures_{name}", LANE / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


MF = _module("make_figures")
HYG = _module("hygiene")


def _reject(token):
    raise ValueError(token)


def _load(path: Path):
    with open(path, encoding="utf-8") as fh:
        return json.loads(fh.read(), parse_constant=_reject)


def _sha(path: Path) -> str:
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def _run(cwd: Path, *args):
    return subprocess.run([sys.executable, "-B", "-W", "error", str(LANE / "make_figures.py"), *args],
                          cwd=str(cwd), env=ENV, capture_output=True, text=True, timeout=600)


def _outputs():
    return [f"{name}.{ext}" for name in MF.FIGURES for ext in ("png", "pdf")] + [MF.DATA_NAME]


def test_check_round_trip_from_another_cwd(tmp_path):
    res = _run(tmp_path, "--check")
    assert res.returncode == 0, res.stdout + res.stderr
    assert "figure check: OK" in res.stdout


def test_check_fails_on_stale_figure_data(tmp_path):
    out = tmp_path / "figs"
    shutil.copytree(FIG, out)
    data = _load(out / MF.DATA_NAME)
    first = sorted(data["inputs_sha256"])[0]
    data["inputs_sha256"][first] = "0" * 64
    with open(out / MF.DATA_NAME, "w", encoding="utf-8") as fh:
        fh.write(MF.dump_data(data))
    res = _run(tmp_path, "--check", "--out", str(out))
    assert res.returncode == 1
    assert "differs" in res.stdout


def test_check_fails_on_missing_figure(tmp_path):
    out = tmp_path / "figs"
    shutil.copytree(FIG, out)
    (out / f"{MF.FIGURES[0]}.pdf").unlink()
    res = _run(tmp_path, "--check", "--out", str(out))
    assert res.returncode == 1
    assert f"missing {MF.FIGURES[0]}.pdf" in res.stdout


def test_every_figure_exists_png_at_300_dpi():
    for name in MF.FIGURES:
        assert (FIG / f"{name}.pdf").is_file(), name
        png = FIG / f"{name}.png"
        assert png.is_file(), name
        with Image.open(png) as im:
            dpi = im.info.get("dpi")
        assert dpi is not None and all(round(v) == 300 for v in dpi), (name, dpi)


def test_pdffonts_lists_only_arial():
    for name in MF.FIGURES:
        fonts = HYG.pdf_fonts(FIG / f"{name}.pdf")
        assert fonts, name
        assert all(f.split("+")[-1].startswith("Arial") for f in fonts), (name, fonts)


def test_hygiene_clean_on_figures_and_sources():
    assert HYG.scan(FIG) == []
    for rel in ("make_figures.py", "tests/test_figures.py"):
        assert HYG.scan_file(LANE / rel, LANE) == [], rel


def test_no_mathtext_anywhere():
    for path in (LANE / "make_figures.py", FIG / MF.DATA_NAME):
        with open(path, encoding="utf-8") as fh:
            assert "$" not in fh.read(), path.name
    assert MF.RC["text.parse_math"] is False
    assert MF.RC["pdf.fonttype"] == 42


def test_input_sha256_match_current_inputs():
    data = _load(FIG / MF.DATA_NAME)
    sha = data["inputs_sha256"]
    assert set(sha) == set(MF.build_data()["inputs_sha256"])
    for rel, digest in sha.items():
        assert not rel.startswith("/") and ".." not in Path(rel).parts, rel
        assert _sha(LANE / rel) == digest, rel


def test_plotted_counts_match_sources():
    data = _load(FIG / MF.DATA_NAME)["figures"]
    gate = _load(LANE / "design_gate.json")
    verdict = _load(LANE / "results/verdict.json")
    f1 = data["fig1_scorecard"]
    assert f1["n_criteria"] == len(gate["criteria"]) == len(verdict["outcomes"])
    assert f1["n_failed"] == sum(len(v) for v in verdict["failed"].values())
    assert f1["verdict"] == verdict["verdict"]
    drawn = [c["id"] for cls in f1["classes"] for g in cls["groups"] for c in g["criteria"]]
    assert sorted(drawn) == sorted(c["id"] for c in gate["criteria"])
    tam = _load(LANE / "results/parts/a_tampers.json")["diagnostics"]
    assert len(data["fig2_tampers"]["vectors"]) == len(tam["vectors"])
    boxes = _load(LANE / "results/parts/b_boxes.json")["measurements"]
    groups = [r["group"] for r in data["fig7_boxes"]["rows"]]
    assert groups.count("central") == 1
    assert groups.count("box_2sigma") == boxes["I_box_rows_2sigma"]
    assert groups.count("box_2sigma") + groups.count("box_3sigma_shell") == boxes["I_box_rows_3sigma"]
    assert groups.count("degenerate_rQD1") == boxes["I_degenerate_rows"]
    eft = _load(LANE / "results/parts/d_eft.json")
    f6 = data["fig6_eft"]
    assert len(f6["channels"]) == eft["measurements"]["I_wilson_channels"]
    assert f6["D_wilson_max_rel_err"] == verdict["outcomes"]["D_wilson_max_rel_err"]["value"]


def test_render_is_byte_deterministic(tmp_path):
    out = tmp_path / "render"
    res = _run(tmp_path, "--out", str(out))
    assert res.returncode == 0, res.stdout + res.stderr
    for name in _outputs():
        assert _sha(out / name) == _sha(FIG / name), name
