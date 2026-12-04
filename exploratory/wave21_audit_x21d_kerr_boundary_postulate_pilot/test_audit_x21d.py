"""Tests for Audit X21D.

Run from this folder:
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 \
ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 python3 -B -m pytest -p no:cacheprovider -W error -v
"""

import copy
import json
import math
import os
import re
import shutil
import struct
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path

import pytest

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import mpmath as mp  # noqa: E402

import audit_core as ac  # noqa: E402
import handoff_x21d as hx  # noqa: E402

LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
PDFFONTS = "/opt/homebrew/bin/pdffonts"
TOKEN = chr(111) + chr(114) + chr(120)
FOLDER = "exploratory/wave21_audit_x21d_kerr_boundary_postulate_pilot"
MAIN = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
LABELS = ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


@pytest.fixture(scope="session", autouse=True)
def remove_bytecode_at_teardown():
    yield
    for pyc in sorted(HERE.rglob("*.pyc")):
        pyc.unlink()
    for cache in sorted(HERE.rglob("__pycache__"), key=lambda p: len(p.parts), reverse=True):
        for leftover in cache.iterdir():
            leftover.unlink()
        cache.rmdir()


def _reject_constant(name):
    raise ValueError(f"non-RFC-8259 constant {name}")


def strict_load(path):
    return json.loads(Path(path).read_text(encoding="utf-8"), parse_constant=_reject_constant)


@pytest.fixture(scope="session")
def results():
    return strict_load(HERE / "audit_results.json")


@pytest.fixture(scope="session")
def handoff():
    return strict_load(HERE / "wave22_audit_handoff.json")


@pytest.fixture(scope="session")
def report():
    return (HERE / "report.md").read_text(encoding="utf-8")


@pytest.fixture(scope="session")
def pairs():
    return ac.draw_mode_samples()


@pytest.fixture(scope="session")
def theirs():
    screen = ac.jload("21d_screen_21d.json")
    return {(m["candidate"], tuple(m["parameters"])): m for m in screen["members"]}


def lean_stdin(source):
    env = dict(os.environ, ELAN_OFFLINE="1")
    return subprocess.run([LEAN, "--stdin"], input=source, capture_output=True, text=True, env=env)


def git(*args):
    return subprocess.run(["git", *args], cwd=HERE, capture_output=True, text=True, check=True).stdout


# ------------------------------------------------------------ environment

def test_environment_caps():
    expected = {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
                "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}
    assert {k: os.environ.get(k) for k in expected} == expected


# ------------------------------------------------------------ provenance

def test_input_manifest_hashes():
    manifest = ac.verify_manifest()
    assert len(manifest) == 10
    assert all(e["commit"].startswith("66f69d9") for e in manifest.values())


def test_manifest_mutation_is_detected(tmp_path, monkeypatch):
    copy_dir = tmp_path / "inputs"
    shutil.copytree(HERE / "inputs", copy_dir)
    target = copy_dir / "21d_prereg_21d.json"
    data = bytearray(target.read_bytes())
    data[-2] = ord(" ") if data[-2] != ord(" ") else ord("\t")
    target.write_bytes(bytes(data))
    monkeypatch.setattr(ac, "INPUTS", copy_dir)
    with pytest.raises(AssertionError):
        ac.verify_manifest()


def test_provenance_record():
    prov = strict_load(HERE / "provenance_checks.json")
    assert prov["all_inherited_inputs_match"] is True
    assert prov["prereg_byte_identical_ef0db23_to_66f69d9"] is True
    changed = prov["files_changed_ef0db23_to_66f69d9"]
    assert len(changed) == 17 and all(line.startswith("A\t") for line in changed)
    assert len(prov["inherited_inputs"]) == 9
    for entry in prov["inherited_inputs"].values():
        assert entry["source_sha256_matches_manifest"] and entry["copy_sha256_matches_manifest"]
        assert entry["copy_content_equals_source"]


def test_hygiene_record_of_audited_track():
    h = strict_load(HERE / "hygiene_21d.json")
    anc = h["ancestry"]
    assert anc["main_35f67a9_ancestor_of_66f69d9"] and anc["ef0db23_ancestor_of_66f69d9"]
    assert anc["main_35f67a9_ancestor_of_audit_HEAD"]
    assert not any(anc["quarantined_ancestor_of_66f69d9"].values())
    assert not any(anc["quarantined_ancestor_of_audit_HEAD"].values())
    assert h["fresh_reproduce"] == {"exit": 0, "byte_identical": {"screen_21d.json": True,
                                                                  "wave22_handoff.json": True}}
    assert h["pytest_unmutated"] == {"exit": 0, "summary": "13 passed"}
    assert len(h["mutations"]) == 3
    assert all(m["caught"] and m["restored_clean"] and m["summary"] == "1 failed, 12 passed"
               for m in h["mutations"])
    lean = h["lean_freeze21d"]
    assert (lean["exit"], lean["warnings"], lean["theorems"], lean["print_axioms_lines"]) == (0, 0, 11, 11)
    assert lean["stderr_empty"] and not lean["sorry_or_native_decide_in_source"]
    assert set(lean["axioms_used"]) <= ALLOWED_AXIOMS
    assert len(lean["mutations"]) == 3 and all(m["breaks"] for m in lean["mutations"])
    assert h["mirror_diff_r"] == {"exit": 0, "output": ""}
    assert h["report_control_bytes"] == 0 and h["text_files_with_control_bytes"] == []
    assert h["strain"] == {"strain_like_files": [], "code_mentions_gwosc_or_hdf5": False,
                           "handoff_flag": False}


def test_ancestry_and_scope_of_this_branch():
    head = git("rev-parse", "HEAD").strip()
    assert subprocess.run(["git", "merge-base", "--is-ancestor", MAIN, head], cwd=HERE).returncode == 0
    for bad in ("c3c4dca", "a0a5f68", "417c8be"):
        assert subprocess.run(["git", "merge-base", "--is-ancestor", bad, head], cwd=HERE).returncode != 0
    committed = git("diff", "--name-only", MAIN, "HEAD").split()
    pending = [line[3:] for line in git("status", "--porcelain", "--untracked-files=all").splitlines()]
    assert all(p.startswith(FOLDER + "/") or p.startswith(FOLDER) for p in committed + pending)


# ------------------------------------------------------------ screen

def test_screen_headlines(results):
    s = results["screen"]
    assert s["members_rescreened"] == 68 and s["samples_per_member"] == 168
    assert s["rows_19e"] == {"lead_g2": 6048, "stress_exact": 2016} and s["rows_total_19e"] == 8064
    assert s["row_totals_per_member_and_lambda"]["20E_aggregates"] == 2268   # x4 Lambda = 9072
    assert s["field_differences_vs_21d"] == [] and s["surrogate_count_mismatches"] == 0
    assert s["max_abs_difference_worst_sampled_margin"] < 1e-15
    assert s["max_abs_difference_worst_envelope_margin"] < 1e-15
    assert s["band_monotonicity_grid_check"] is True
    c = s["candidates"]
    expected = {"P-M": (1, 0, 1, 1), "P-D": (1, 1, 0, 0), "P-B": (3, 0, 3, 0),
                "P-AQ": (50, 28, 22, 12), "P-II": (12, 3, 9, 6), "P-FN": (1, 0, 1, 1)}
    for name, (n, fails, clears, env) in expected.items():
        got = c[name]
        assert (got["members"], got["members_with_guarded_failure"], got["members_clearing_all_168"],
                got["members_clearing_all_21_envelopes"]) == (n, fails, clears, env), name
        assert got["outcome_reachable_under_frozen_rules"] == got["outcome_21d"]
        assert got["outcome_21d"] in ("FAIL", "UNDETERMINED")
    assert s["P-D_sampled_margin"] == pytest.approx(0.005318844075952, abs=1e-15)
    assert s["P-FN_sampled_margin"] == pytest.approx(-0.497340577962024, abs=1e-15)
    assert c["P-B"]["best_worst_sampled_margin"][1] == pytest.approx(-2.8078414364913892e-06, rel=1e-9)
    p2 = {tuple(r["parameters"]): r for r in s["member_records"] if r["candidate"] == "P-II"}
    assert p2[("0.003", "infinity")]["worst_envelope_margin"] == pytest.approx(-6.950269e-4, abs=1e-9)


@pytest.mark.parametrize("name, params", [
    ("P-D", ()), ("P-FN", ()), ("P-M", ()), ("P-B", ("0.1",)),
    ("P-II", ("0.003", "infinity")), ("P-AQ", ("4log2", "1/10", True)),
])
def test_recompute_stratified_members(pairs, theirs, name, params):
    mine = ac.screen_member(name, params, pairs)
    other = theirs[(name, params)]
    assert mine["sample_counts"] == other["sample_counts"]
    assert abs(mine["worst_sampled_margin"] - other["worst_sampled_signed_loop_margin_numerical"]) < 1e-14
    assert mine["envelope_cleared_pairs"] == other["guarded_band_peak_envelope_cleared_pairs"]


def test_mutated_wall_parameter_is_caught(pairs, theirs):
    """Key-input mutation: d = 0.003 -> 0.0003 must not reproduce 21D's record."""
    other = theirs[("P-II", ("0.003", "infinity"))]
    mutated = ac.screen_member("P-II", ("0.0003", "infinity"), pairs)
    assert mutated["sample_counts"] != other["sample_counts"]
    assert mutated["sample_counts"].get("fails", 0) > 0


def test_mutated_gain_input_is_caught(pairs, theirs):
    """Key-input mutation: raising every archived gain by 1% flips a clearing P-II member."""
    bumped = copy.deepcopy(pairs)
    for pair in bumped.values():
        for s in pair["samples"]:
            s["gain"] = s["gain"] * Q(101, 100)
    other = theirs[("P-II", ("0.01", "1"))]
    mine = ac.screen_member("P-II", ("0.01", "1"), bumped)
    assert mine["sample_counts"] != other["sample_counts"]


def test_frozen_rule_never_passes(results):
    outcomes = {c["outcome_reachable_under_frozen_rules"] for c in results["screen"]["candidates"].values()}
    assert outcomes <= {"FAIL", "UNDETERMINED"}


# ------------------------------------------------------------ certificates

def test_certificates(results):
    c = results["certificates"]
    assert c["P-B_quadrature_vs_closed_form_and_lower_bound"] == "holds at all 168 samples"
    assert 0 <= c["P-B_min_A_minus_lower_bound"] < 1e-25
    assert c["P-B_log_modulus_poisson_integral"] == pytest.approx(-14.078107006, rel=1e-9)
    assert c["exact_boltzmann_poisson_integral_truncated_at_1e6"] < -43
    assert c["triangle_hilbert_sup"] == pytest.approx(1.762747174039086, rel=1e-12)
    assert c["Zb_over_A_bound_two_triangles_per_weight"] == pytest.approx(1.5031075068604371, rel=1e-12)
    assert c["Zb_over_A_bound_two_triangles_per_weight"] <= 2 and c["four_lambda_A_bound_holds"]
    assert c["near_corotation_(G^2-1)/x_max"] < 0.14 < 2*math.pi


@mp.workdps(40)
def test_boltzmann_closed_form_and_bound():
    for x in (mp.mpf("0.001"), mp.mpf("0.3"), mp.mpf(2), mp.mpf(10)):
        a_b = ac.boltzmann_attenuation(x)
        closed = 32*mp.log1p((x/32)**2) + 2*x*mp.atan(32/x)
        assert abs(a_b - closed) < mp.mpf(10)**-25
        assert a_b >= mp.pi*x - x*x/32 - mp.mpf(10)**-30
    f = mp.mpf(1)/mp.sqrt(2)
    tri = (1 + f)*mp.log(1 + f) - 2*f*mp.log(f) - (1 - f)*mp.log(1 - f)
    assert abs(tri - mp.mpf("1.762747174039086")) < mp.mpf(10)**-14


# ------------------------------------------------------------ probe 4

def test_probe4_headlines(results):
    p = results["probe4_fn_conversion"]
    assert p["label"] == "POSTULATED-extension" and "cross-family" in p["status"]
    assert p["converted_energy_reflectivity"] == 0.5 and p["converted_samples"] == 168
    assert p["converted_max_margin"] == pytest.approx(-0.497340577962024, abs=1e-15)
    assert p["converted_envelope_margin"] == pytest.approx(-0.497340577712024, abs=1e-15)
    assert p["result"] == "PASS-CONVERTED (gain gate)"
    assert p["ts_two_forms_max_relative_gap"] < 1e-30
    assert p["frame_boost_max_relative_deviation"] < 1e-60 and p["frame_tilt_max"] < 1e-30
    lo, hi = p["psi4_only_misread_RE_range"]
    assert lo == pytest.approx(0.09557057418, rel=1e-8) and hi > 1e6
    assert p["family_pass_bound_these_draws"] == pytest.approx(0.9947092958570816, rel=1e-12)
    assert p["family_pass_bound_any_kerr_spin"] == pytest.approx(1/math.sqrt(2.38), rel=1e-14)


def test_probe4_rows_recomputed(pairs):
    rows = ac.fn_conversion(pairs)
    stored = strict_load(HERE / "probe4_rows.json")
    assert len(rows) == len(stored) == 168
    gains = {(k[0], k[1], s["label"]): s["gain"] for k, p in pairs.items() for s in p["samples"]}
    for mine, old in zip(rows, stored):
        assert mine == old
        g = gains[(mine["draw"], mine["mode"], mine["label"])]
        assert mine["converted_margin"] == pytest.approx(float(g/2 - 1), abs=1e-15)


def test_flux_constant_and_frame():
    assert Q(64, 4) * Q(1, 4) * Q(1, 4) == 1
    geometry = ac.jload("21d_inputs_geometry.json")
    draw = geometry[2]
    dev, tilt, delta = ac.fn_frame_at_wall(str(draw["spin"]), str(draw["r_plus"]),
                                           str(draw["r_wall_offset_M"]), "0.5")
    assert abs(dev) < mp.mpf(10)**-60 and tilt < mp.mpf(10)**-30 and delta > 0


# ------------------------------------------------------------ probe 5

def test_multiplicity_exact(results):
    local = Q(27, 10000*8*6*3)
    assert local == Q(3, 160000)
    floors = {Q(27, 10000): 370, local: 53333, Q(27, 10000*8*3): 8888, Q(27, 10000*8): 2962}
    for alpha, n in floors.items():
        assert ac.floor_windows(alpha) == n
        assert (n + 1)*alpha >= 1 > n*alpha
    p5 = results["probe5_multiplicity"]
    assert p5["local_alpha_exact"] == "3/160000"
    assert sorted(p5["floors"].values()) == [370, 2962, 8888, 53333]
    assert p5["one_sided_z"] == pytest.approx(4.12236646453118, rel=1e-12)
    assert p5["windows_in_4096s_file"] == {"first_echo_window_0.32s": 12800,
                                           "program_window_32s_over_19": 2432}
    assert max(p5["windows_in_4096s_file"].values()) < 53333
    need = p5["hours_of_coincident_data_needed"]
    assert need["first_echo_window_0.32s|frozen_local_27/(10000*8*6*3)"] == pytest.approx(53333*0.32/3600)
    assert need["program_window_32s_over_19|frozen_local_27/(10000*8*6*3)"] == pytest.approx(53333*32/19/3600)


def test_echo_geometry(results):
    geo = results["probe5_multiplicity"]["echo_geometry"]
    assert len(geo) == 7
    for g in geo:
        assert g["proper_distance_over_planck_source_frame"] == pytest.approx(1.0, abs=1e-12)
        if g["draw"].startswith("GW250114"):
            assert 0.012 <= g["round_trip_detector_frame_s"] <= 0.300
    bound = results["probe5_multiplicity"]["gw250114_published_bound"]
    assert bound["arxiv"] == "2610.12429" and bound["R_s_90pct_upper"] == 0.059
    assert 0.5/bound["R_s_90pct_upper"] == pytest.approx(8.47, abs=0.01)


# ------------------------------------------------------------ handoff

def _leaves(obj, path=()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _leaves(v, path + (k,))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from _leaves(v, path + (i,))
    else:
        yield path


def _set(obj, path, value):
    for key in path[:-1]:
        obj = obj[key]
    obj[path[-1]] = value


def _get(obj, path):
    for key in path:
        obj = obj[key]
    return obj


def test_handoff_consistent(handoff, results, report):
    assert handoff == json.loads(json.dumps(hx.build(results), allow_nan=False))
    assert hx.check(handoff, results, report) == []
    assert handoff["severity_tally"] == {"CRITICAL": 0, "MAJOR": 2, "MINOR": 2, "VERIFIED_PASS": 7, "OPEN": 5}
    assert handoff["verdicts"]["f_overall"] == "STOP"
    assert handoff["verdicts"]["f_echo_line_recommendation"] == "KILL (scoped)"
    assert handoff["gate5"] == "no movement; no derived credit"
    assert (handoff["strain_data_opened"], handoff["remote_spend_usd"], handoff["pushed"],
            handoff["pr_opened"]) == (False, 0, False, False)


def test_every_handoff_leaf_mutation_is_caught(handoff, results, report):
    paths = list(_leaves(handoff))
    assert len(paths) > 60
    for path in paths:
        mutated = copy.deepcopy(handoff)
        old = _get(mutated, path)
        if isinstance(old, bool):
            new = not old
        elif isinstance(old, (int, float)):
            new = old + 1
        else:
            new = str(old) + " MUTATED"
        _set(mutated, path, new)
        assert hx.check(mutated, results, report), path


def test_report_mutation_is_caught(handoff, results, report):
    assert hx.check(handoff, results, report.replace(handoff["verdict_line"], ""))
    assert hx.check(handoff, results, report.replace("| MAJOR |", "| MINOR |"))


# ------------------------------------------------------------ hygiene

def test_report_structure(report):
    data = (HERE / "report.md").read_bytes()
    assert not [b for b in data if (b < 0x20 and b not in (9, 10)) or b == 0x7F]
    headings = re.findall(r"^## (.+)$", report, re.M)
    assert headings[-1] == "Honest Open Limits"
    for task in ("(a)", "(b)", "(c)", "(d)", "(e)", "(f)"):
        assert any(h.startswith(task) for h in headings), task
    assert "**Certified" in report and "**Numerical" in report
    rows = re.findall(r"^\| ([FVO]\d) \| ([A-Z_]+) \|", report, re.M)
    assert len(rows) == 16 and all(label in LABELS for _, label in rows)
    assert "\\lvert" in report and "\\Psi_4" in report     # LaTeX backslashes survived
    assert "POSTULATED-extension" in report


def test_literature_ledger(report):
    lines = (HERE / "literature.tsv").read_text(encoding="utf-8").splitlines()
    header, rows = lines[0].split("\t"), [ln.split("\t") for ln in lines[1:]]
    assert all(len(r) == len(header) for r in rows)
    ids = [r[0] for r in rows]
    assert len(ids) == len(set(ids)) == 25
    cited = set(re.findall(r"\b(\d{4}\.\d{5})\b", report))
    assert cited <= set(ids)
    assert "25 arXiv IDs" in report
    assert all(r[2].startswith(("alphaXiv", "ID-title match")) for r in rows)


def test_decisions_tsv():
    lines = (HERE / "decisions.tsv").read_text(encoding="utf-8").splitlines()
    assert lines[0] == "id\tchoice\treason\tprovenance"
    assert len(lines) == len(set(lines))
    ids = [ln.split("\t")[0] for ln in lines[1:]]
    assert len(ids) == len(set(ids)) and all(len(ln.split("\t")) == 4 for ln in lines)


def test_strict_json_everywhere():
    files = sorted(HERE.rglob("*.json"))
    assert len(files) >= 8
    for path in files:
        strict_load(path)
        if path.parent == HERE:
            assert b"NaN" not in path.read_bytes() and b"Infinity" not in path.read_bytes()


def test_banned_token_absent():
    for path in sorted(HERE.rglob("*")):
        assert TOKEN not in path.name.lower(), path
        if path.is_file():
            assert TOKEN.encode() not in path.read_bytes().lower(), path
    if git("rev-parse", "HEAD").strip() != MAIN:          # after the audit commit exists
        assert TOKEN not in git("log", "-1", "--format=%B").lower()


def test_no_strain_inputs():
    names = [p.name.lower() for p in HERE.rglob("*") if p.is_file()]
    assert not [n for n in names if n.endswith((".hdf5", ".h5", ".gwf"))]
    pattern = re.compile("|".join(["gw" + "osc", "url" + "open", "import " + "requests", "h5" + "py"]), re.I)
    for name in ("audit_core.py", "reproduce.py", "stage_inputs.py", "handoff_x21d.py"):
        assert not pattern.search((HERE / name).read_text(encoding="utf-8")), name
    manifest = strict_load(HERE / "downloads_manifest.json")
    assert manifest["strain_data_downloaded"] is False
    assert manifest["downloads"][0]["sha256"] == \
        "8c6ce50b5239f9635567fd258fd1773bb774cd79473e35bf2e827ac819246bce"


def test_figure_fonts_and_resolution():
    pdf, png = HERE / "fig_probe4_fn_conversion.pdf", HERE / "fig_probe4_fn_conversion.png"
    out = subprocess.run([PDFFONTS, str(pdf)], capture_output=True, text=True, check=True).stdout
    fonts = {line.split()[0].split("+", 1)[-1] for line in out.splitlines()[2:] if line.strip()}
    assert fonts and fonts <= {"ArialMT", "Arial-BoldMT"}
    data = png.read_bytes()
    i = data.index(b"pHYs")
    x_ppm, y_ppm, unit = struct.unpack(">IIB", data[i + 4:i + 13])
    assert unit == 1 and round(x_ppm * 0.0254) == round(y_ppm * 0.0254) == 300
    assert "$" not in (HERE / "reproduce.py").read_text(encoding="utf-8")


# ------------------------------------------------------------ Lean

def test_lean_compiles_clean():
    version = subprocess.run([LEAN, "--version"], capture_output=True, text=True).stdout
    assert "version 4.36.0" in version
    source = (HERE / "AuditX21D.lean").read_text(encoding="utf-8")
    assert not re.search(r"^import ", source, re.M)
    assert not re.search(r"\bsorry\b|native_decide", source)
    result = lean_stdin(source)
    assert result.returncode == 0 and result.stderr == ""
    assert "warning" not in result.stdout.lower() and "error" not in result.stdout.lower()
    assert len(re.findall(r"^theorem ", source, re.M)) == 18
    lines = result.stdout.splitlines()
    assert len(lines) == 7
    used = {a.strip() for m in re.findall(r"depends on axioms: \[([^]]*)\]", result.stdout)
            for a in m.split(",")}
    assert used <= ALLOWED_AXIOMS


@pytest.mark.parametrize("before, after", [
    ("isFloor 1440000 53333", "isFloor 1440000 53332"),
    ("then Outcome.fail else Outcome.undetermined", "then Outcome.fail else Outcome.familyPass"),
    ("1005318844575952 / 1000000000000000", "2000000000000002 / 1000000000000000"),
    ("(hy : 0 ≤ y)", "(hy : y ≤ 0)"),
    ("⟨true, true, true, false⟩ = Outcome.undetermined", "⟨true, true, true, true⟩ = Outcome.undetermined"),
])
def test_lean_live_mutations(before, after):
    source = (HERE / "AuditX21D.lean").read_text(encoding="utf-8")
    assert source.count(before) == 1
    result = lean_stdin(source.replace(before, after))
    assert result.returncode != 0 and "error" in result.stdout.lower()
