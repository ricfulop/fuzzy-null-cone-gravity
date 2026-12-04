#!/usr/bin/env python3
"""Wave 14 Gate 1 tests: Lattice v2 (live Lean, mutation controls), audit consolidation,
figures, hygiene and ancestry.

    python3 -m pytest -p no:cacheprovider -q test_wave14_gate1.py
"""

from __future__ import annotations

import csv
import json
import math
import os
import re
import shutil
import subprocess
import tempfile
from fractions import Fraction as F
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
LV2 = HERE / "lattice_v2"
LEAN_FILE = LV2 / "wave14_reverse_physics_lattice_v2.lean"
RESULTS = LV2 / "lattice_v2_results.json"
SUMMARY = HERE / "audit_summary.json"
FIG_DIR = HERE / "figures"
LEAN_BIN = os.environ.get(
    "LEAN_BIN", "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
)
PDFFONTS = shutil.which("pdffonts") or "/opt/homebrew/bin/pdffonts"
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
MAIN_SHA = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
GATE0_SHA = "2e64ac64e1ea8be85bcbd61117dd4b0f1fe780dd"
QUARANTINED = "c3c4dca"
BRANCH = "research/wave14-gate1-audit-and-lattice-v2-2026-12-02"
FALLBACK_REPO = Path("/Users/ricfulop/OpenResearch/fuzzy-null-cone-gravity")
BANNED = "".join(chr(c) for c in (111, 114, 120))


def _lean(path: Path) -> subprocess.CompletedProcess:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return subprocess.run([LEAN_BIN, str(path)], capture_output=True, text=True, env=env, cwd=str(path.parent))


@pytest.fixture(scope="session", autouse=True)
def _no_bytecode_left():
    yield
    for p in HERE.rglob("*.pyc"):
        p.unlink()
    for d in sorted(HERE.rglob("__pycache__"), reverse=True):
        if d.is_dir() and not any(d.iterdir()):
            d.rmdir()


@pytest.fixture(scope="session")
def compiled():
    proc = _lean(LEAN_FILE)
    out = proc.stdout + proc.stderr
    joined = re.sub(r",\n\s+", ", ", out)
    axioms = {m.group(1): [a.strip() for a in m.group(2).split(",") if a.strip()]
              for m in re.finditer(r"'([^']+)' depends on axioms: \[([^\]]*)\]", joined)}
    for m in re.finditer(r"'([^']+)' does not depend on any axioms", joined):
        axioms[m.group(1)] = []
    return proc, out, axioms


@pytest.fixture(scope="session")
def results():
    return json.loads(RESULTS.read_text(encoding="utf-8"))


# ---------------------------------------------------------------------------
# Lean: live compile, axioms, static scan
# ---------------------------------------------------------------------------

def test_lean_compiles_clean(compiled):
    proc, out, _ = compiled
    assert proc.returncode == 0, out[-2000:]
    assert not re.search(r":\d+:\d+: (warning|error)", out), out[-2000:]


def test_lean_every_theorem_has_standard_axioms(compiled):
    _, _, axioms = compiled
    src = re.sub(r"/-.*?-/", "", LEAN_FILE.read_text(), flags=re.S)
    n_thm = len(re.findall(r"^\s*theorem\s", src, flags=re.M))
    assert n_thm == 57
    assert len(axioms) == n_thm
    for name, ax in axioms.items():
        assert set(ax) <= ALLOWED, (name, ax)
        assert "sorryAx" not in ax


def test_lean_static_hygiene():
    src = LEAN_FILE.read_text()
    code = re.sub(r"--[^\n]*", "", re.sub(r"/-.*?-/", "", src, flags=re.S))
    assert not re.search(r"\b(sorry|admit)\b", code)
    assert "native_decide" not in code
    assert not re.search(r"^\s*(axiom|import|unsafe|opaque)\b", code, flags=re.M)


def test_lattice_edges_reference_checked_theorems(results, compiled):
    _, _, axioms = compiled
    edges = results["lattice"]["edges"]
    assert results["lattice"]["edge_type_counts"] == {"iff": 8, "implies": 5, "independent": 6, "excludes": 2}
    for e in edges:
        assert e["lean_theorem"] in axioms, e
        assert set(axioms[e["lean_theorem"]]) <= ALLOWED
    ids = {n["id"] for n in results["lattice"]["nodes"]}
    for e in edges:
        assert e["src"] in ids and e["dst"] in ids


# ---------------------------------------------------------------------------
# Lean: live mutation negative controls (each mutation must be rejected)
# ---------------------------------------------------------------------------

MUTATIONS = [
    ("ghost_free_prior_weakened",
     "theorem modelC_ghost_free_never_phantom (w0 β : Rat) (hw : -1 ≤ w0)",
     "theorem modelC_ghost_free_never_phantom (w0 β : Rat) (hw : -2 ≤ w0)"),
    ("desy5_wa_sign_flipped", "def desy5_wa : Rat := -798 / 1000", "def desy5_wa : Rat := 798 / 1000"),
    ("ixpe_xi_literal_inflated", "def xiBLLac : Rat := 327 / 10 ^ 14", "def xiBLLac : Rat := 327 / 10 ^ 10"),
    ("corner_identity_constant", "36 * (n + 2) + 27) := by", "36 * (n + 2) + 28) := by"),
    ("so3_ward_residual_zeroed",
     "so3Trunc.jac (-1, -1, -1) (-1, -1, 0) (-1, 0, -1) = (0, 0, -1) ∧",
     "so3Trunc.jac (-1, -1, -1) (-1, -1, 0) (-1, 0, -1) = (0, 0, 0) ∧"),
    ("box_countermodel_point_inside",
     "Convex triangle ∧ TightBox triangle triBox ∧ InBox triBox (1, 3) ∧ ¬ triangle (1, 3)",
     "Convex triangle ∧ TightBox triangle triBox ∧ InBox triBox (3, 1) ∧ ¬ triangle (3, 1)"),
    ("slice_max_above_benchmark", "def sliceMaxNoJ0 : Rat := 1516 / 1000", "def sliceMaxNoJ0 : Rat := 2300 / 1000"),
    ("nu_floor_at_l_100",
     "(nuNum 400 : Rat) < (10396 / 10000) * (10396 / 10000) * (98696 / 10000) * (nuDen 400 : Rat)",
     "(nuNum 100 : Rat) < (10396 / 10000) * (10396 / 10000) * (98696 / 10000) * (nuDen 100 : Rat)"),
]


@pytest.mark.parametrize("name,old,new", MUTATIONS, ids=[m[0] for m in MUTATIONS])
def test_lean_mutation_rejected(name, old, new):
    src = LEAN_FILE.read_text()
    assert src.count(old) == 1, f"mutation anchor not unique for {name}"
    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / "mutant.lean"
        p.write_text(src.replace(old, new), encoding="utf-8")
        proc = _lean(p)
        out = proc.stdout + proc.stderr
        assert proc.returncode != 0 and re.search(r":\d+:\d+: error", out), f"{name} was accepted"


# ---------------------------------------------------------------------------
# Python cross-checks recomputed live
# ---------------------------------------------------------------------------

def test_model_c_wcdm_identity_live():
    import numpy as np
    from scipy.integrate import solve_ivp
    for w0, b in [(-0.85, 0.10), (-0.88, 0.15), (-1.0, 0.10)]:
        om0 = 0.31
        sol = solve_ivp(lambda n, y: [-3 * y[0] + b * y[1], -3 * (1 + w0) * y[1] - b * y[1]],
                        (0.0, -math.log(4.0)), [om0, 1 - om0], rtol=1e-12, atol=1e-14, dense_output=True)
        z = np.linspace(0, 3, 61)
        y = sol.sol(-np.log1p(z))
        ws, W = w0 + b / 3, 3 * w0 + b
        e2 = (om0 + b * (1 - om0) / W) * (1 + z) ** 3 + 3 * w0 * (1 - om0) / W * (1 + z) ** (3 * (1 + ws))
        assert np.max(np.abs((y[0] + y[1]) / e2 - 1)) < 1e-9
        assert 1 + ws >= 0


def test_cpl_literals_match_pinned_track4(results):
    mc = results["model_c"]
    assert all(mc["lean_cpl_literals_match_recorded_medians"].values())
    for fit in mc["cpl_recorded_fits"].values():
        assert fit["crosses"] and 0 < fit["a_cross"] < 1


def test_nu_bounds_live():
    num = lambda l: ((2 * l - 1) * (2 * l + 1) * (2 * l + 3)) ** 2
    den = lambda l: 6 * (l - 1) * l ** 2 * (l + 1) ** 2 * (l + 2)
    for l in range(2, 400):
        assert 3 * num(l) - 32 * den(l) == 144 * l**4 + 288 * l**3 + 180 * l**2 + 36 * l + 27
        assert num(l + 1) * den(l) < num(l) * den(l + 1)
    nu2 = math.sqrt(num(2) / (math.pi**2 * den(2)))
    nu_inf = math.sqrt(32 / (3 * math.pi**2))
    assert abs(nu2 - 1.1370578) < 1e-6 and abs(nu_inf - 1.0395957) < 1e-6
    assert nu_inf < 1.0396 < nu2 < 1.1371
    assert F(num(400)) < F(10396, 10000) ** 2 * F(98696, 10000) * den(400)


def test_ward_closure_live():
    import numpy as np
    rng = np.random.default_rng(7)
    P = np.array([[0, -1, 0], [0, 1, 0], [0, 0, 1]], dtype=float)
    assert np.allclose(P @ P, P)
    worst, jmax = 0.0, 0.0
    for _ in range(40):
        a, b, c = rng.standard_normal((3, 3))
        brL = lambda x, y: P @ np.cross(x, y)
        J = brL(brL(a, b), c) + brL(brL(b, c), a) + brL(brL(c, a), b)
        lk = lambda x: x - P @ x
        Q = P @ np.cross(lk(np.cross(a, b)), c) + P @ np.cross(lk(np.cross(b, c)), a) + P @ np.cross(lk(np.cross(c, a)), b)
        worst, jmax = max(worst, np.abs(J + Q).max()), max(jmax, np.abs(J).max())
    assert worst < 1e-12 and jmax > 1e-2


def test_liv_countermodel_and_hardcoded_flag(results):
    liv = results["liv"]
    assert liv["countermodel_passes_all_bounds"] and liv["countermodel_nonzero"]
    assert liv["track4_verdict_flag_is_hardcoded_literal"] is True
    assert 1.86e30 < liv["E_QG_biref_GeV_from_literals"] < 1.87e30
    assert 535 < liv["ratio_EQG1_over_Ms"] < 536


def test_island_numbers_match_wave13_audit(results):
    isl = results["island"]
    assert isl["audit13"]["lean_literals_match"] and isl["audit13"]["exclusion_robust_to_rounding"]
    assert isl["audit13"]["certified_infeasible_std"] and isl["audit13"]["certified_infeasible_no_j0"]
    assert isl["p2s_c1_g2_below_box_ceiling"] and isl["p2s_c1_g2_over_slice_max_no_j0"] > 1.47


# ---------------------------------------------------------------------------
# Audit consolidation
# ---------------------------------------------------------------------------

def test_lead_track4_split_probe_live():
    """L-M1: re-run the import matrix live (git archive into a temp dir; no checkout)."""
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    proc = subprocess.run(["python3", "track4_split_probe.py"], cwd=HERE / "audit_lead",
                          capture_output=True, text=True, env=env)
    assert proc.returncode == 0, proc.stderr[-2000:]
    res = json.loads((HERE / "audit_lead" / "probes_lead_results.json").read_text(encoding="utf-8"))
    anc = res["ancestry"]
    assert anc["track4_contains_quarantined"] and not anc["revphys_contains_quarantined"]
    assert not anc["main_contains_quarantined"]
    assert anc["track4_merge_base_with_main"] == anc["revphys_merge_base_with_main"] == "9bc6a7f"
    v = res["verdict"]
    assert v["track4_cherry_pickable_as_is"] is False
    assert v["front_b_splittable_with_gate0_rewire"] is True
    assert v["front_a_blocked_by"] == v["front_c_blocked_by"] == "module1d_kerr_superradiant_echo_phase"
    only = res["import_matrix"]["track4_only"]["imports"]
    assert all(not x["ok"] and x["missing_module"] == "dataset_loaders" for x in only.values())
    assert all(not m for m in res["dl_calls_missing_from_gate0_w14"].values())


SUBAUDITS = {
    "audit_track4_front_a": "findings_front_a.md",
    "audit_track4_front_bc": "findings_front_bc.md",
    "audit_revphys_paper2": "findings_revphys_paper2.md",
}


def test_subaudit_deliverables_present():
    for folder, findings in SUBAUDITS.items():
        d = HERE / folder
        assert (d / findings).is_file(), folder
        assert any(d.glob("test_*.py")), folder
        assert any(d.glob("probes_*_results.json")), folder
        txt = (d / findings).read_text(encoding="utf-8")
        assert "Honest Open Limits" in txt, folder


def test_summary_counts_match_findings_files():
    summary = json.loads(SUMMARY.read_text(encoding="utf-8"))
    sev = ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS")
    total = {s: 0 for s in sev}
    for area in summary["areas"]:
        ids = area["finding_ids"]
        assert len(ids) == len(set(ids)), area["name"]
        for s in sev:
            assert area["counts"][s] == sum(1 for f in area["findings"] if f["severity"] == s)
            total[s] += area["counts"][s]
    assert summary["totals"] == total
    report = (HERE / "report.md").read_text(encoding="utf-8")
    for s in sev:
        assert f"| **{total[s]}**" in report or f"**{total[s]}**" in report


def test_citation_evidence():
    ev = json.loads((HERE / "audit_citations" / "citation_evidence.json").read_text(encoding="utf-8"))
    assert all(v["exists"] for v in ev["sources"].values())
    assert "CL-HBAR, CL-HENT and CL-CST are equivalent" in ev["source_quotes"]["Thm11"]
    assert "Orthogonal states are mutually exclusive" in ev["source_quotes"]["Thm7_and_BR_defs"]
    assert "S \\ge 0" in ev["paper2_claims"]["line758"]
    assert [f["severity"] for f in ev["findings"]] == ["CRITICAL", "CRITICAL", "MAJOR", "MAJOR", "MINOR"]


# ---------------------------------------------------------------------------
# Figures and hygiene
# ---------------------------------------------------------------------------

def test_figures_arial_only_and_no_mathtext():
    pdfs = sorted(FIG_DIR.glob("*.pdf"))
    assert len(pdfs) >= 2
    for pdf in pdfs:
        out = subprocess.run([PDFFONTS, str(pdf)], capture_output=True, text=True, check=True).stdout
        # pdffonts prints embedded subsets as "ABCDEF+ArialMT"; strip the subset tag.
        fonts = {ln.split()[0].split("+")[-1] for ln in out.splitlines()[2:] if ln.strip()}
        assert fonts and fonts <= {"ArialMT", "Arial-BoldMT"}, (pdf.name, fonts)
        assert pdf.with_suffix(".png").is_file() and pdf.with_suffix(".svg").is_file()
        svg = pdf.with_suffix(".svg").read_text(encoding="utf-8")
        assert "$" not in svg
    src = (HERE / "make_wave14_gate1_figures.py").read_text(encoding="utf-8")
    assert "$" not in src


def test_strict_json_everywhere():
    def reject(c):
        raise ValueError(f"non-finite constant {c}")
    for p in HERE.rglob("*.json"):
        json.loads(p.read_text(encoding="utf-8"), parse_constant=reject)


def test_decisions_tsv_unique_rows():
    for p in HERE.rglob("decisions*.tsv"):
        with p.open(encoding="utf-8", newline="") as fh:
            rows = list(csv.reader(fh, delimiter="\t"))
        assert rows[0][:3] == ["timestamp", "component", "decision"], p
        body = [tuple(r) for r in rows[1:] if r]
        assert len(body) == len(set(body)), p


def test_banned_token_absent():
    for p in HERE.rglob("*"):
        if p.is_file() and p.suffix in {".py", ".md", ".json", ".tsv", ".lean", ".svg", ".sh", ".txt"}:
            assert BANNED not in p.read_text(encoding="utf-8", errors="ignore").lower(), p
        if p.is_file():
            assert BANNED not in p.name.lower(), p


def test_report_has_required_sections():
    txt = (HERE / "report.md").read_text(encoding="utf-8")
    for s in ("## Honest Open Limits", "Severity", "Lattice v2", "rebase", "file://"):
        assert s in txt, s


def _repo() -> Path:
    for p in [HERE, *HERE.parents]:
        if (p / ".git").exists():
            return p
    return FALLBACK_REPO


def test_ancestry_clean():
    repo = _repo()
    ref = "HEAD" if (repo / ".git").exists() and repo != FALLBACK_REPO else BRANCH

    def anc(a, b):
        return subprocess.run(["git", "-C", str(repo), "merge-base", "--is-ancestor", a, b]).returncode

    assert anc(MAIN_SHA, ref) == 0
    assert anc(GATE0_SHA, ref) == 0
    assert anc(QUARANTINED, ref) == 1
    assert anc("a0a5f68", ref) == 1 and anc("d0e2d6f", ref) == 1
