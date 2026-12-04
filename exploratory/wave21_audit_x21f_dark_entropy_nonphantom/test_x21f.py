import csv
import hashlib
import json
import os
import pathlib
import re
import subprocess
import tempfile
from copy import deepcopy
from fractions import Fraction

import pytest
import sympy as sp

import reproduce as r

ROOT = r.ROOT
ALLOWED_SUFFIXES = {".md", ".lean", ".py", ".json", ".tsv", ".png", ".pdf"}
BANNED = bytes((111, 114, 120))


@pytest.fixture(scope="session", autouse=True)
def clear_bytecode():
    yield
    for bytecode in ROOT.rglob("*.pyc"):
        bytecode.unlink()
    for cache in sorted(ROOT.rglob("__pycache__"), reverse=True):
        cache.rmdir()


@pytest.fixture(scope="session")
def built():
    return r.handoff()


def strict_load(path):
    def unique(pairs):
        data = dict(pairs)
        assert len(data) == len(pairs), "duplicate key"
        return data

    def reject(token):
        raise ValueError(token)

    return json.loads(pathlib.Path(path).read_text(), object_pairs_hook=unique, parse_constant=reject)


def in_repo():
    return r.in_repository()


def git(*args):
    return subprocess.run(["git", *args], cwd=ROOT, check=True, capture_output=True,
                          text=True).stdout


def git_code(*args):
    return subprocess.run(["git", *args], cwd=ROOT, capture_output=True).returncode


# ------------------------------------------------------------------ environment
def test_environment():
    missing = {k: v for k, v in r.ENVIRONMENT.items() if os.environ.get(k) != v}
    assert not missing, f"set the contract environment first: {missing}"


# ------------------------------------------------------------------ handoff
def test_handoff_matches_recomputation(built):
    assert r.validate_handoff(built)
    assert strict_load(ROOT / r.HANDOFF) == json.loads(r.canonical(built))


def leaf_paths(node, prefix=()):
    if isinstance(node, dict):
        if not node:
            yield prefix
        for key, value in node.items():
            yield from leaf_paths(value, prefix + (key,))
    elif isinstance(node, list):
        if not node:
            yield prefix
        for index, value in enumerate(node):
            yield from leaf_paths(value, prefix + (index,))
    else:
        yield prefix


def get_path(node, path):
    for key in path:
        node = node[key]
    return node


def set_path(node, path, value):
    for key in path[:-1]:
        node = node[key]
    node[path[-1]] = value


def altered(value):
    if isinstance(value, bool):
        return not value
    if isinstance(value, (int, float)):
        return value + 1
    if isinstance(value, str):
        return value + "<changed>"
    if isinstance(value, list):
        return value + ["<changed>"]
    if isinstance(value, dict):
        return {"<changed>": True}
    return "<changed>"


def test_every_handoff_leaf_mutation_is_detected(built):
    stored = strict_load(ROOT / r.HANDOFF)
    paths = list(leaf_paths(stored))
    assert len(paths) > 200
    reference = r.canonical(built)
    for path in paths:
        mutated = deepcopy(stored)
        if path:
            set_path(mutated, path, altered(get_path(stored, path)))
        assert r.canonical(mutated) != reference, path


@pytest.mark.parametrize("path,value", [
    (("verdicts", "e_outcome_class"), "CONDITIONAL"),
    (("witness_v2", "plus", "one_plus_w_dark_a1"), "1/4"),
    (("quoted_inputs", "x19f_inventory", "ready"), 1),
    (("severity", "MINOR"), 2),
    (("total_nec", "Union3", "w0_threshold_a1"), -1.3),
])
def test_named_handoff_mutations_fail_validation(built, path, value):
    stored = strict_load(ROOT / r.HANDOFF)
    set_path(stored, path, value)
    with tempfile.TemporaryDirectory() as tmp:
        target = pathlib.Path(tmp) / r.HANDOFF
        target.write_text(json.dumps(stored, indent=2, sort_keys=True))
        with pytest.raises(AssertionError):
            r.validate_handoff(built, target)


# ------------------------------------------------------------------ exact headlines
def test_exact_headlines_from_fractions(built):
    one = Fraction(1)
    # V2 at a = 1: dark densities 5 and 3, enthalpies +1 and -1 (x = 1).
    assert built["witness_v2"]["plus"]["one_plus_w_dark_a1"] == str(one / 5)
    assert built["witness_v2"]["minus"]["one_plus_w_dark_a1"] == str(-one / 3)
    assert built["witness_v2"]["fixed_dust"]["rho_D=4a"]["one_plus_w_dark"] == "-1/3"
    assert built["witness_v2"]["fixed_dust"]["rho_D=4/a"]["one_plus_w_dark"] == "1/3"
    # V3 at a = 3/4: rho_fit = 3/(2a) - 1/(2 a^3), p = -1/a.
    a = Fraction(3, 4)
    rho_fit = Fraction(3, 2) / a - Fraction(1, 2) / a ** 3
    pressure = -1 / a
    assert str(rho_fit) == built["witness_v3"]["fit_today_density_a_3_4"] == "22/27"
    assert str((rho_fit + pressure) / rho_fit) == built["witness_v3"]["fit_today_one_plus_w_a_3_4"]
    assert built["witness_v3"]["fit_today_one_plus_w_a_3_4"] == "-7/11"
    assert built["witness_v3"]["fit_early_one_plus_w"] == "1/3"
    # Global witness at a = 1: dark 6 with enthalpy 2 - 4/3, dark 4 with enthalpy -4/3.
    assert built["witness_global"]["nonphantom"]["one_plus_w_dark_a1"] == str((2 - Fraction(4, 3)) / 6)
    assert built["witness_global"]["phantom"]["one_plus_w_dark_a1"] == str(Fraction(-4, 3) / 4)
    for key in ("residual_dark", "residual_dust"):
        for split in ("plus", "minus"):
            assert built["witness_v2"][split][key] == "0"
        for split in ("nonphantom", "phantom"):
            assert built["witness_global"][split][key] == "0"
    for key in ("residual_dark", "residual_dust", "residual_total"):
        assert built["witness_v3"][key] == "0"
    for key, value in built["identities"].items():
        if key.endswith("_residual"):
            assert value == "0", key
    assert built["witness_v2"]["stated_domain_z_max"] == pytest.approx(4 ** (1 / 3) - 1, abs=1e-6)


def test_continuity_detects_wrong_pressure():
    _, residual = r.component(4 - r.A ** -3, sp.Integer(-3))
    assert sp.simplify(sp.sympify(residual)) != 0
    _, residual = r.component(4 - r.A ** -3, sp.Integer(-4))
    assert residual == 0


def test_cd_counterexample(built):
    cd = built["cd"]
    assert cd["spectrum_H"] == ["0", "2"] and cd["spectrum_q"] == ["0", "1"]
    assert cd["expectation_minus_sin2"] == "0" and cd["derivative_minus_sin2t"] == "0"
    assert (cd["derivative_at_pi_over_4"], cd["derivative_at_3pi_over_4"]) == ("1", "-1")
    assert cd["norm"] == "1" and cd["state_purity"] == "1"
    values = [Fraction(v) for v in cd["cayley_q_sequence"]]
    assert values == [Fraction(0), Fraction(16, 25), Fraction(576, 625), Fraction(1936, 15625)]
    assert values[1] > values[0] and values[3] < values[2]
    illustration = cd["random_budget_sector_illustration"]
    assert illustration["min_eigenvalue_H"] > 0
    assert illustration["min_rate"] < 0 < illustration["max_rate"]


def test_total_fluid_margins(built):
    for sample in r.SAMPLES:
        row = built["total_nec"][sample]
        om = row["omega_m"]
        assert row["w0_threshold_a1"] == pytest.approx(-1 - om / (1 - om), abs=1e-4)
        assert row["w0"] - row["w0_threshold_a1"] > 0.5
        assert row["min_one_plus_w_total_z_le_3"] > 0.4
        assert row["min_one_plus_w_dark_z_le_3"] < 0
        crossing = 1 + (1 + row["w0"]) / row["wa"]
        assert row["phantom_crossing_z"] == pytest.approx(1 / crossing - 1, abs=1e-3)
    assert built["total_nec"]["Union3"]["Q_nonphantom"] == pytest.approx(12.1491, abs=1e-4)


def test_fit_provenance():
    raw = None
    if in_repo():
        raw = subprocess.run(["git", "show", f"{r.FIT_SOURCE['commit']}:{r.FIT_SOURCE['path']}"],
                             cwd=ROOT, check=True, capture_output=True).stdout
    else:
        raw = r.FIT_COPY.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == r.FIT_SOURCE["sha256"]


# ------------------------------------------------------------------ Lean
def test_lean(built):
    lean = built["lean"]
    assert lean["version"] == "4.36.0"
    assert len(lean["theorems"]) == 7
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    assert all(set(axioms) <= allowed for axioms in lean["theorems"].values())
    assert lean["warnings"] == 0 and lean["placeholders"] == 0
    assert len(lean["mutations"]) >= 3
    assert set(lean["mutations"].values()) == {"compilation_failed"}
    source = (ROOT / r.LEAN_FILE).read_bytes()
    assert source.startswith(b"import Init\n")
    assert not re.search(rb"\b(sorry|admit|native_decide)\b", source)


def frozen_block(text):
    start = text.index("inductive Verdict where")
    end = text.index("def atFamilyThreshold") if "def atFamilyThreshold" in text else text.index("theorem frozenRuleMasksConditional")
    return text[start:end].strip()


def test_frozen_rule_copy_is_verbatim():
    if in_repo():
        frozen = git("show", f"{r.PREREG}:{r.TRACK_DIR}/Prereg21F.lean")
    else:
        frozen = (r.TRACK_MIRROR / "Prereg21F.lean").read_text()
    ours = (ROOT / r.LEAN_FILE).read_text()
    assert frozen_block(frozen) == frozen_block(ours)


# ------------------------------------------------------------------ replay and custody
def test_replay_of_21f(built):
    replay = built["replay_21f"]
    assert replay["baseline"] == {"passed": 9, "failed": 0, "skipped": 0, "failed_tests": []}
    assert replay["restored"] == replay["baseline"]
    assert replay["reproduce_exit"] == 0
    caught = replay["mutations_caught_by"]
    assert caught.pop("format_control_unmutated") == []
    assert len(caught) == 5 and all(caught.values())
    assert replay["files_unchanged_after_replay"] is True
    assert replay["mirror_identical"] is True
    assert len(replay["sign21f_mutations"]) == 6
    assert set(replay["sign21f_mutations"].values()) == {"compilation_failed"}


def test_custody():
    if not in_repo():
        assert {p.name: r.sha256(p) for p in r.TRACK_MIRROR.iterdir()} == r.TRACK_SHA256
        return
    c = r.CUSTODY
    assert (git("rev-parse", f"{r.PREREG}^").strip() == r.BASE) is c["prereg_parent_is_base"]
    assert (git("rev-parse", f"{r.RESULTS}^").strip() == r.PREREG) is c["results_parent_is_prereg"]
    assert (git_code("merge-base", "--is-ancestor", r.BASE, r.RESULTS) == 0) is c["base_is_ancestor_of_results"]
    assert (git_code("merge-base", "--is-ancestor", r.PREREG, r.RESULTS) == 0) is c["prereg_is_ancestor_of_results"]
    bad = [q for q in r.QUARANTINED if git_code("merge-base", "--is-ancestor", q, r.RESULTS) == 0]
    assert bad == c["quarantined_ancestors_of_results"] == []
    for q in r.QUARANTINED:
        assert git_code("merge-base", "--is-ancestor", q, "HEAD") == 1
    assert git_code("merge-base", "--is-ancestor", r.BASE, "HEAD") == 0
    names = sorted(pathlib.PurePath(p).name for p in
                   git("diff-tree", "--no-commit-id", "--name-only", "-r", r.PREREG).split())
    assert names == c["prereg_commit_files"]
    added = git("diff-tree", "--no-commit-id", "--name-status", "-r", r.RESULTS).splitlines()
    assert sorted(pathlib.PurePath(line.split("\t")[1]).name for line in added
                  if line.startswith("A\t")) == c["results_commit_added_files"]
    assert len(added) == len(c["results_commit_added_files"])
    changed = git("diff", "--name-only", r.PREREG, r.RESULTS, "--",
                  f"{r.TRACK_DIR}/Prereg21F.lean", f"{r.TRACK_DIR}/prereg_21f.json").split()
    assert changed == c["prereg_files_changed_by_results"]
    times = git("log", "--format=%cI", "-1", r.PREREG).strip(), git("log", "--format=%cI", "-1", r.RESULTS).strip()
    assert times == (c["prereg_time"], c["results_time"])
    for name, digest in r.TRACK_SHA256.items():
        blob = subprocess.run(["git", "show", f"{r.RESULTS}:{r.TRACK_DIR}/{name}"], cwd=ROOT,
                              check=True, capture_output=True).stdout
        assert hashlib.sha256(blob).hexdigest() == digest


def test_commit_messages_clean():
    if not in_repo():
        return
    messages = git("log", "--format=%B", f"{r.BASE}..HEAD")
    messages += git("log", "--format=%B", f"{r.BASE}..{r.RESULTS}")
    assert BANNED not in messages.lower().encode()


# ------------------------------------------------------------------ hygiene
def test_folder_hygiene():
    for path in ROOT.iterdir():
        if path.is_dir():
            assert path.name == "__pycache__"
            continue
        assert path.suffix in ALLOWED_SUFFIXES, path.name
        assert BANNED not in path.name.lower().encode()
        payload = path.read_bytes()
        if path.suffix in {".png", ".pdf"}:
            continue
        payload.decode("utf-8")
        assert BANNED not in payload.lower(), path.name
        assert not [b for b in payload if (b < 32 and b not in (9, 10)) or b == 127], path.name
        if path.suffix == ".json":
            strict_load(path)
        if path.suffix == ".lean":
            assert payload.startswith(b"import Init\n")


def test_decisions_tsv():
    with (ROOT / "decisions.tsv").open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    assert len(rows) >= 15
    assert all(all(value for value in row.values()) for row in rows)
    assert len({tuple(row.values()) for row in rows}) == len(rows)
    assert len({row["id"] for row in rows}) == len(rows)


def test_report_structure(built):
    report = (ROOT / "report.md").read_text()
    headings = [line for line in report.splitlines() if line.startswith("## ")]
    assert headings[-1] == "## Honest Open Limits"
    for label in ("(a)", "(b)", "(c)", "(d)", "(e)", "(f)"):
        assert f"## {label}" in report
    for severity, count in built["severity"].items():
        found = re.findall(rf"\*\*{severity} X-[A-Za-z]+\d+\.\*\*", report)
        assert len(found) == count, severity
    assert "Certified" in report and "Numerical" in report
    for verdict in ("CLEAN", "COMPLETE", "CONFIRMED", "NOT-DERIVABLE", "KILL"):
        assert verdict in report
    for value in ("-7/11", "1/5", "-1/3", "1/9", "2284/45", "-1.4809", "12.149", "0 of 17"):
        assert value in report, value
    assert r"\dot" in report and r"\rho" in report
    for paragraph in report.split("\n\n"):
        text = re.sub(r"`[^`]*`", "", paragraph).replace("$$", "").replace(r"\$", "")
        assert text.count("$") % 2 == 0, paragraph[:80]
        for math in re.findall(r"\$([^$]*)\$", text):
            assert math.count("{") == math.count("}"), math
    for block in re.findall(r"((?:^\|.*\n)+)", report, flags=re.M):
        widths = {len(re.split(r"(?<!\\)\|", row.strip())) for row in block.splitlines()}
        assert len(widths) == 1, block[:80]


def test_figure_fonts_and_resolution(built):
    assert built["figure"]["pdf_fonts"] == ["ArialMT"]
    png = (ROOT / r.FIGURE_STEM).with_suffix(".png").read_bytes()
    index = png.index(b"pHYs")
    ppm = int.from_bytes(png[index + 4:index + 8], "big")
    assert abs(ppm * 0.0254 - 300) < 0.5
    figure_source = pathlib.Path(r.__file__).read_text().split("def make_figure")[1].split("def figure_fonts")[0]
    assert "$" not in figure_source


def test_dr3_metadata_only(built):
    check = built["dr3_check"]
    assert check["dr3_bao_public"] is False and check["measurements_opened"] is False
    assert all(url.startswith(("https://data.desi.lbl.gov/", "https://www.desi.lbl.gov/"))
               for url in check["urls"])
    assert built["dr3_data_accessed"] is False
    assert built["remote_spend_usd"] == 0 and built["pushed"] is False
