"""Tests for the W48-XDESERT harvest, analysis, verdict, figures and lane hygiene."""
from __future__ import annotations

import hashlib
import json
import re
import shutil
import subprocess
import sys
import zlib
from binascii import unhexlify
from pathlib import Path

import pytest

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parents[1]
RES = HERE / "results"
SPARK = RES / "spark"
FIG = HERE / "figures"
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import reproduce  # noqa: E402
import verdict as frozen  # noqa: E402

BANNED = "".join(chr(c) for c in (111, 114, 120))
HOST_PREFIX = "/" + "Users" + "/"
TIMING_KEYS = ("seconds", "timing", "elapsed", "runtime")
ROWS = ("C1a_N1_unbroken_Z3lep", "C1a_N2_broken_Z3lep_flavon", "C1b_PatiSalam")
FROZEN_W47 = "DESERT_COMPLETE_JOINT_SOLUTION_FOUND"


def load(p: Path):
    return reproduce.strict_json(p.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def verdict_rec():
    return load(RES / "verdict.json")


@pytest.fixture(scope="module")
def analysis():
    return load(RES / "analysis.json")


# ---------------------------------------------------------------------------
# Task-0 freeze and Spark archive
# ---------------------------------------------------------------------------
def test_task0_files_hash_to_freeze():
    for rel, want in reproduce.TASK0_SHA256.items():
        assert hashlib.sha256((HERE / rel).read_bytes()).hexdigest() == want, rel


def test_task0_files_equal_freeze_commit_when_git_is_available():
    if shutil.which("git") is None:
        pytest.skip("git not available")
    top = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=HERE, capture_output=True, text=True)
    if top.returncode != 0:
        pytest.skip("not inside a git checkout")
    for rel in reproduce.TASK0_SHA256:
        frozen_bytes = subprocess.run(["git", "show", f"4f154ff0:{reproduce.LANE_REL}/{rel}"], cwd=HERE,
                                      capture_output=True, check=True).stdout
        assert frozen_bytes == (HERE / rel).read_bytes(), rel


def test_ledger_and_archived_file_hashes():
    led = load(RES / "spark_ledger.json")
    for k, v in reproduce.LEDGER_EXPECT.items():
        assert led[k] == v, k
    assert 1 <= led["workers"] <= 4
    assert led["peak_rss_mb"] < 4096.0
    assert set(led["files"]) == set(reproduce.SPARK_FILES)
    for name, ent in led["files"].items():
        blob = (SPARK / name).read_bytes()
        assert hashlib.sha256(blob).hexdigest() == ent["sha256"], name
        assert len(blob) == ent["bytes"], name


def test_spark_ran_this_lane_code_and_the_merged_lanes():
    snap = load(SPARK / "snapshot_custody.json")
    assert len(snap["w48_code"]) == 6
    for name, digest in snap["w48_code"].items():
        assert hashlib.sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    n = 0
    for rec in snap["lanes"].values():
        assert rec["present"]
        for rel, digest in rec["files"].items():
            n += 1
            assert hashlib.sha256((reproduce.REPO / rel).read_bytes()).hexdigest() == digest, rel
    assert n == 63


# ---------------------------------------------------------------------------
# verdict and analysis records
# ---------------------------------------------------------------------------
def test_verdict_recomputes_through_frozen_reducer(verdict_rec):
    lab = frozen.verdict(verdict_rec["refute_triggers"], verdict_rec["amend_triggers"], verdict_rec["controls_resolved"])
    assert lab == verdict_rec["label"] == "REFUTED"
    assert verdict_rec["fired_refute"] == sorted(k for k, v in verdict_rec["refute_triggers"].items() if v)
    assert verdict_rec["fired_amend"] == sorted(k for k, v in verdict_rec["amend_triggers"].items() if v)
    assert verdict_rec["fired_refute"] == ["R3_w47_reducer_flips_under_F2", "R5_w47_reducer_flips_under_F123"]
    assert [k.split("_")[0] for k in verdict_rec["fired_amend"]] == ["A3", "A4", "A5", "A6", "A7", "A8", "A9"]
    assert verdict_rec["controls_resolved"] is True


def test_refute_triggers_follow_w47_labels(verdict_rec, analysis):
    labels = verdict_rec["w47_labels"]
    assert labels == {k: v["label"] for k, v in analysis["w47_labels"].items()}
    for n, key in (("F1", "R2"), ("F2", "R3"), ("F3", "R4"), ("F123", "R5")):
        trig = next(v for k, v in verdict_rec["refute_triggers"].items() if k.startswith(key + "_"))
        assert trig == (labels[n] != FROZEN_W47), n
    assert labels["F0"] == FROZEN_W47
    assert verdict_rec["refute_triggers"]["R1_custody_provenance_broken"] is False
    assert not any(analysis["r1_parts"].values())


def test_controls_all_true(analysis):
    assert analysis["controls"] and all(analysis["controls"].values())


def test_repair_sets_change_only_their_declared_fields(analysis):
    sets = analysis["repair_sets"]

    def changes(s):
        out = set()
        for row in ROWS:
            for k, v in s["candidates"][row].items():
                if sets["F0"]["candidates"][row][k] != v:
                    out.add((row, k))
        for k, v in s["global_checks"].items():
            if sets["F0"]["global_checks"][k] != v:
                out.add(("global", k))
        if s["controls_resolved"] != sets["F0"]["controls_resolved"]:
            out.add(("controls", "controls_resolved"))
        return out

    f1_fields = {(ROWS[0], "full_2loop_consistent_rges"), (ROWS[0], "joint_gauge_unification_proton_and_species_safe"),
                 (ROWS[0], "global_2loop_higgs_stability_2sigma_and_perturbative"),
                 (ROWS[1], "full_2loop_consistent_rges"), (ROWS[1], "joint_gauge_unification_proton_and_species_safe"),
                 (ROWS[1], "global_2loop_higgs_stability_2sigma_and_perturbative"),
                 (ROWS[2], "joint_gauge_unification_proton_and_species_safe"),
                 (ROWS[2], "global_2loop_higgs_stability_2sigma_and_perturbative"),
                 ("global", "pati_salam_2loop_audit_resolved")}
    f2_fields = {(ROWS[0], "neutrino_fork_resolved_masses_baryogenesis_proton_safe"),
                 (ROWS[1], "neutrino_fork_resolved_masses_baryogenesis_proton_safe"),
                 ("global", "both_neutrino_fork_options_analyzed")}
    f3_fields = {(ROWS[0], "live_w261r2_1loop_threshold_matched_admissible"),
                 (ROWS[1], "live_w261r2_1loop_threshold_matched_admissible")}
    extra = {("global", "lean_certificate_and_reproducibility_verified"), ("controls", "controls_resolved")}
    assert changes(sets["F1"]) <= f1_fields
    assert changes(sets["F2"]) <= f2_fields
    assert changes(sets["F3"]) <= f3_fields
    assert changes(sets["F123"]) <= f1_fields | f2_fields | f3_fields | extra
    # the F2 flip: the N2 neutrino flag and the both-options global check turn False
    assert changes(sets["F2"]) == {(ROWS[1], "neutrino_fork_resolved_masses_baryogenesis_proton_safe"),
                                   ("global", "both_neutrino_fork_options_analyzed")}
    assert sets["F2"]["candidates"][ROWS[1]]["neutrino_fork_resolved_masses_baryogenesis_proton_safe"] is False


def test_f2_flip_is_the_majorana_clause_only(analysis):
    f2 = analysis["F2_flags"]
    assert f2["N1_pass"] is True and f2["N2_pass"] is False
    failing = [k for k, v in f2["N2_parts"].items() if not v]
    assert failing == ["majorana_perturbativity"]
    radial = analysis["diagnostics"]["radial_vev_reading"]
    assert radial["F2_flags"]["N2_pass"] is True
    assert radial["F2"]["label"] == radial["F123"]["label"] == FROZEN_W47


def test_majorana_threshold_rule(analysis):
    maj = analysis["diagnostics"]["majorana_perturbativity"]
    four_pi = maj["four_pi"]
    assert [round(maj["by_kappa"][k]["max_y2"], 9) for k in ("1", "sqrt(2)", "2")] == [100.0, 50.0, 25.0]
    assert all(v["max_y2"] > four_pi for v in maj["by_kappa"].values())
    rad = maj["diagnostic_radial_by_kappa"]
    assert [round(rad[k]["max_y2"], 9) for k in ("1", "sqrt(2)", "2")] == [16.0, 8.0, 4.0]
    assert [rad[k]["within_4pi"] for k in ("1", "sqrt(2)", "2")] == [False, True, True]


def test_a7_recount_from_records(analysis):
    box = load(SPARK / "p1a_box.json")
    for arch, want in (("N1", 0), ("N2", 25)):
        sub = [r for r in box["records"] if r["arch"] == arch and max(abs(r["kt"]), abs(r["ks"]), abs(r["kh"])) <= 2]
        fails = [r for r in sub if not r["a7_pass"]]
        assert len(sub) == 125
        assert len(fails) == want == analysis["A7"]["box"][arch]["failures_2sigma"]
    n2 = [r for r in box["records"] if r["arch"] == "N2" and max(abs(r["kt"]), abs(r["ks"]), abs(r["kh"])) <= 2
          and not r["a7_pass"]]
    assert {r["ks"] for r in n2} == {2}
    assert {tuple(r["a7_reasons"]) for r in n2} == {("ceiling_100p5",)}
    assert all(r["unification"]["M_U_GeV"] > r["species"]["ceiling_100p5_GeV"] for r in n2)
    assert analysis["A7"]["fired"] is True and analysis["A7"]["box_fired"] is True
    assert analysis["A7"]["decay_fired"] is False
    cross = analysis["diagnostics"]["a7_crossings"]
    assert 1.8 < cross["N2_alpha_s_offset_sigma_at_ceiling"] < 2.0
    assert -2.9 < cross["N1_alpha_s_offset_sigma_at_floor"] < -2.6


def test_spark_files_have_no_task_errors():
    for name in reproduce.SPARK_FILES:
        obj = load(SPARK / name)
        recs = obj.get("records") if isinstance(obj, dict) else None
        if isinstance(recs, list):
            assert not any(isinstance(r, dict) and "error" in r for r in recs), name


# ---------------------------------------------------------------------------
# strict JSON, timings, hygiene, figures
# ---------------------------------------------------------------------------
def _items(obj):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield str(k), v
            yield from _items(v)
    elif isinstance(obj, list):
        for v in obj:
            yield from _items(v)


def test_results_are_strict_json_without_timing_values():
    files = sorted(RES.glob("*.json")) + sorted(SPARK.glob("*.json"))
    assert len(files) >= 21
    for p in files:
        obj = load(p)
        if p.name == "spark_ledger.json":
            continue  # the run record keeps wall time and the runtime string by design
        bad = [k for k, v in _items(obj) if any(t in k.lower() for t in TIMING_KEYS)
               and isinstance(v, (int, float)) and not isinstance(v, bool)]
        assert not bad, (p.name, bad[:5])


def _pdf_streams(blob: bytes):
    for m in re.finditer(rb"<<(.*?)>>\s*stream\r?\n", blob, re.S):
        start = m.end()
        end = blob.find(b"endstream", start)
        data = blob[start:end].rstrip(b"\r\n")
        filters = re.findall(rb"/(ASCIIHexDecode|FlateDecode|AHx|Fl)\b", m.group(1))
        for f in filters:
            if f in (b"ASCIIHexDecode", b"AHx"):
                data = unhexlify(re.sub(rb"\s", b"", data).rstrip(b">"))
            else:
                try:
                    data = zlib.decompress(data)
                except zlib.error:
                    data = b""
        yield data


def _png_text(blob: bytes) -> bytes:
    out, i = [], 8
    while i < len(blob):
        n = int.from_bytes(blob[i:i + 4], "big")
        kind, body = blob[i + 4:i + 8], blob[i + 8:i + 8 + n]
        if kind == b"tEXt":
            out.append(body)
        elif kind == b"zTXt":
            key, _, rest = body.partition(b"\0")
            out.append(key + b" " + zlib.decompress(rest[1:]))
        elif kind == b"iTXt":
            out.append(body)
        i += 12 + n
    return b"\n".join(out)


def _lane_files():
    for p in sorted(HERE.rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts and ".pytest_cache" not in p.parts:
            yield p


def test_no_banned_token_or_host_paths():
    hits = []
    for p in _lane_files():
        blob = p.read_bytes()
        if p.suffix == ".pdf":
            texts = [blob, *_pdf_streams(blob)]
        elif p.suffix == ".png":
            texts = [_png_text(blob)]
        else:
            texts = [blob]
        for t in texts:
            low = t.lower()
            if BANNED.encode() in low or HOST_PREFIX.lower().encode() in low:
                hits.append(str(p.relative_to(HERE)))
                break
    assert not hits, hits


def test_no_bytecode_caches():
    assert not [p for p in HERE.rglob("__pycache__")]
    assert not [p for p in HERE.rglob("*.pyc")]


def test_pdf_text_has_no_banned_token_when_pdftotext_exists():
    tool = shutil.which("pdftotext")
    if tool is None:
        pytest.skip("pdftotext not available")
    for pdf in sorted(FIG.glob("*.pdf")):
        text = subprocess.run([tool, str(pdf), "-"], capture_output=True, text=True, check=True).stdout.lower()
        assert BANNED not in text and HOST_PREFIX.lower() not in text, pdf.name


def test_figures_pdf_and_png_pairs_arial_only_300dpi():
    pdfs = sorted(FIG.glob("*.pdf"))
    assert len(pdfs) == 5
    for pdf in pdfs:
        png = pdf.with_suffix(".png")
        assert png.is_file(), png.name
        fonts = {f.decode().split("+")[-1] for f in re.findall(rb"/BaseFont\s*/([A-Za-z0-9+\-_,]+)", pdf.read_bytes())}
        assert fonts and all(f.startswith("Arial") for f in fonts), (pdf.name, fonts)
        blob = png.read_bytes()
        i = blob.find(b"pHYs")
        assert i > 0, png.name
        ppx = int.from_bytes(blob[i + 4:i + 8], "big")
        assert abs(ppx - 300 / 0.0254) < 1.0, (png.name, ppx)


def test_pdffonts_reports_only_arial_when_available():
    tool = shutil.which("pdffonts")
    if tool is None:
        pytest.skip("pdffonts not available")
    for pdf in sorted(FIG.glob("*.pdf")):
        rows = subprocess.run([tool, str(pdf)], capture_output=True, text=True, check=True).stdout.splitlines()[2:]
        names = {r.split()[0].split("+")[-1] for r in rows if r.strip()}
        assert names and all(n.startswith("Arial") for n in names), (pdf.name, names)


# ---------------------------------------------------------------------------
# report
# ---------------------------------------------------------------------------
def test_report_states_the_recorded_verdict_and_numbers(verdict_rec, analysis):
    text = (HERE / "report.md").read_text(encoding="utf-8").replace("\u2212", "-")
    assert f"**Verdict: {verdict_rec['label']}**" in text
    for k in verdict_rec["fired_refute"] + verdict_rec["fired_amend"]:
        assert k.split("_")[0] in text
    cross = analysis["diagnostics"]["a7_crossings"]
    assert f"{cross['N2_alpha_s_offset_sigma_at_ceiling']:+.2f}" in text
    assert f"{cross['N1_alpha_s_offset_sigma_at_floor']:+.2f}" in text
    a6 = analysis["A6"]
    assert f"{a6['N1_eta_standard']:.3e}".replace("e-09", "e-9") in text.replace("e-09", "e-9")
    assert f"{a6['N2_eta_standard']:.4e}".replace("e-09", "e-9") in text.replace("e-09", "e-9")
    led = load(RES / "spark_ledger.json")
    assert led["runId"] in text and led["expId"] in text and led["experiment_commit"] in text
