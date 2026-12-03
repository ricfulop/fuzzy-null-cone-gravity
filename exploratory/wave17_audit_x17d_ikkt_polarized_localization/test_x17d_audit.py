"""X17D audit tests.  Run from this folder with
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 \
    PYTHONDONTWRITEBYTECODE=1 python3 -m pytest -p no:cacheprovider -W error -v
"""
from __future__ import annotations

import copy
import json
import math
import os
import re
import subprocess
from fractions import Fraction
from pathlib import Path

import pytest
from PIL import Image

import build_handoff
import ikkt_core as c
import lean_checks_x17d
import residues as R

ROOT = Path(__file__).resolve().parent
RES = ROOT / "results"
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
BRANCH = "research/wave17-audit-x17d-ikkt-polarized-localization-2026-12-03"
TOKEN = bytes((111, 114, 120))


def _reject_constant(tok):
    raise ValueError(f"non-RFC-8259 constant {tok}")


def _unique(pairs):
    out = dict(pairs)
    if len(out) != len(pairs):
        raise ValueError("duplicate JSON key")
    return out


def strict_load(path):
    return json.loads(Path(path).read_text(), parse_constant=_reject_constant, object_pairs_hook=_unique)


@pytest.fixture(scope="session", autouse=True)
def clean_bytecode():
    yield
    for f in ROOT.rglob("*.pyc"):
        f.unlink()
    for d in sorted(ROOT.rglob("__pycache__"), key=lambda p: len(p.parts), reverse=True):
        d.rmdir()


# ---------------------------------------------------------------- environment and hygiene

def test_environment_caps():
    keys = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "TORCH_NUM_THREADS", "ELAN_OFFLINE",
            "PYTHONDONTWRITEBYTECODE")
    assert tuple(os.environ.get(k) for k in keys) == ("2", "2", "2", "4", "1", "1")


def test_banned_token_strict_json_and_tables():
    for f in ROOT.rglob("*"):
        if "__pycache__" in f.parts:
            continue
        assert TOKEN not in f.name.lower().encode(), f
        if f.is_file():
            assert TOKEN not in f.read_bytes().lower(), f
            if f.suffix == ".json":
                strict_load(f)
    with pytest.raises(ValueError):
        json.loads('{"a": NaN}', parse_constant=_reject_constant)
    with pytest.raises(ValueError):
        json.loads('{"a": 1, "a": 2}', object_pairs_hook=_unique)
    lines = (ROOT / "decisions.tsv").read_text().splitlines()
    assert len(lines) == len(set(lines)) and len({x.split("\t")[0] for x in lines}) == len(lines)
    assert all(len(x.split("\t")) == 3 for x in lines)
    assert all(len(x.split("\t")) == 4 for x in (ROOT / "sources.tsv").read_text().splitlines())


def test_report_bytes_latex_and_structure():
    raw = (ROOT / "report.md").read_bytes()
    bad = [b for b in raw if b < 32 and b not in (9, 10)]
    assert bad == [], f"control bytes in report.md: {sorted(set(bad))}"
    text = raw.decode("utf-8")
    spans = re.findall(r"\$[^$\n]+\$", text)
    assert len(spans) > 20 and all("\\" in s or not re.search(r"(?<![\\A-Za-z])(frac|Omega|sum|prod|langle|sqrt)(?![A-Za-z])", s)
                                   for s in spans)
    for cmd in ("\\frac", "\\Omega", "\\langle", "\\operatorname"):
        assert cmd in text
    assert text.rsplit("\n## ", 1)[1].splitlines()[0] == "Honest Open Limits"
    for word in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN", "CONFIRMED"):
        assert word in text
    for probe in range(1, 8):
        assert re.search(rf"^## Probe {probe}: \S.*", text, flags=re.M), probe
    assert "Certified versus numerical" in text
    for name in ("README.md",):
        assert all(b >= 32 or b in (9, 10) for b in (ROOT / name).read_bytes())


def test_figure_fonts_and_resolution():
    with Image.open(ROOT / "audit_overview.png") as im:
        assert im.format == "PNG" and tuple(round(v) for v in im.info["dpi"]) == (300, 300)
    out = subprocess.run(["/opt/homebrew/bin/pdffonts", str(ROOT / "audit_overview.pdf")], capture_output=True,
                         text=True, check=True).stdout.splitlines()
    fonts = {ln.split()[0].split("+")[-1] for ln in out[2:] if ln.strip()}
    assert fonts and fonts <= {"ArialMT", "Arial-BoldMT"}
    assert "$" not in (ROOT / "plot_audit.py").read_text()


def test_git_provenance():
    def git(*a):
        return subprocess.run(["git", *a], cwd=ROOT, capture_output=True, text=True)
    assert git("branch", "--show-current").stdout.strip() == BRANCH
    assert git("merge-base", "--is-ancestor", BASE, "HEAD").returncode == 0
    for q in ("c3c4dca", "a0a5f68", "417c8be"):
        assert git("merge-base", "--is-ancestor", q, "HEAD").returncode == 1, q
    changed = git("diff", "--name-only", BASE, "HEAD").stdout.split()
    assert all(Path(p).parts[:2] == ("exploratory", ROOT.name) for p in changed)
    assert TOKEN.decode() not in git("log", "-1", "--format=%B").stdout.lower()


# ---------------------------------------------------------------- independent core

def test_combinatorics_and_normalization_chain():
    assert [len(list(c.partitions(n))) for n in range(1, 7)] == [1, 2, 3, 5, 7, 11]
    assert [c.h_block(a) for a in (2, 3, 4, 5)] == [Fraction(125, 128), Fraction(1000, 1029), Fraction(1331, 1372),
                                                    Fraction(10648, 10985)]
    for n in (2, 3, 4, 5):
        for part in c.partitions(n):
            assert abs(c.log_C_R_eq362(part) - c.log_C_R_appendix(part)) < 1e-11
            assert abs(c.log_prefactor_from_chain(part) - math.log(c.prefactor_float(part))) < 1e-11
    assert sum(Fraction(1, d * d) for d in (1, 2, 3, 6)) == c.divisor_target(6) == Fraction(25, 18)


def test_first_principles_eigenvalue_product():
    for sizes, m in (((1, 2), (0.0, 0.37)), ((1, 1, 2), (0.0, 0.21, -0.4)), ((2, 2), (0.1, -0.3))):
        a = c.log_abs_first_principles(sizes, m, 1.7)
        b = c.log_abs_closed_form(sizes, m, 1.7)
        assert abs(a - b) < 1e-10, (sizes, a, b)


def test_live_mutation_of_audit_integrand(monkeypatch):
    """Mutating this audit's own pair factor (exponent 3 -> 1) must break the N = 2 closed-form anchor."""
    import run_anchors_n2 as A
    ref = A.erfc_form_over_P2(2.0)
    assert abs(sum(c.trapezoid_sector(p, 2.0)["z"] for p in c.partitions(2)) / ref - 1) < 1e-12
    orig = c.pair_factor_y2

    def mutated(y2, a, b):
        return orig(y2, a, b) ** (1.0 / 3.0)
    monkeypatch.setattr(c, "pair_factor_y2", mutated)
    z = sum(c.trapezoid_sector(p, 2.0)["z"] for p in c.partitions(2))
    assert abs(z / ref - 1) > 1e-3


def test_live_mutation_of_residue_prefactor(monkeypatch):
    def z_total(n):
        return sum((R.GQ(v) if not isinstance(v, R.GQ) else v).re for v in R.all_sectors(n).values())
    assert z_total(3) == Fraction(10, 9) and z_total(4) == Fraction(21, 16)
    monkeypatch.setattr(R, "prefactor_exact", lambda part: (Fraction(1, math.factorial(len(part))) *
                                                           math.prod(c.h_block(a) for a in part), len(part)))
    assert z_total(3) != Fraction(10, 9)


# ---------------------------------------------------------------- headline numbers

HEADLINE = {  # (N, Omega): (Z_SU / P_N, <Tr phi^2>_SU), audit values
    (3, 2.0): (44.35146554877905, -8.461284859041179),
    (3, 4.2): (13.891437369909273, 2.36040006537167),
    (3, 8.0): (517053684325.6949, 17.99999998517083),
    (4, 2.0): (188.81539862871412, -12.036447285102023),
    (4, 4.2): (193.86762907554012, 10.786705975296842),
    (4, 8.0): (2.003094657202916e29, 45.0),
}


def test_headline_totals_and_agreement():
    comp = strict_load(RES / "comparison.json")
    for t in comp["totals"]:
        z, tr = HEADLINE[(t["N"], t["omega"])]
        assert t["Z_SU_over_PN_audit"] == pytest.approx(z, rel=1e-9)
        assert t["trphi2_SU_audit"] == pytest.approx(tr, rel=1e-9)
    s = comp["summary"]
    assert s["n_sector_rows"] == 24
    assert s["max_rel_dev_z_gauss"] < 1e-11 and s["max_rel_dev_trphi2_gauss"] < 1e-10
    assert s["max_rel_dev_z_adaptive"] < 1e-6 and s["max_rel_dev_trphi2_adaptive"] < 1e-6
    assert s["max_rel_dev_Z_total_gauss"] < 1e-12 and s["max_rel_dev_Z_total_adaptive"] < 1e-7
    assert s["max_dev_over_17d_error_z_gauss"] < 1 and s["max_dev_over_17d_error_z_adaptive"] < 1
    ref8 = strict_load(RES / "refine_omega8.json")["rows"]
    assert max(r["rel_z_17d_gauss_vs_ref"] for r in ref8) < 1e-13
    assert all(r["rel_z_step0p65_vs_ref"] < 1e-14 for r in ref8 if r["reference"] == "mpmath")


def test_identity_and_n2_anchors():
    trap = strict_load(RES / "trapezoid.json")
    assert max(d["rel_diff"] for d in trap["derivative"]) < 5e-9
    i17 = strict_load(RES / "identity_17d.json")
    assert max(r["rel_diff"] for r in i17["rows"] if r["rule"] == "gauss") < 1e-10
    anc = strict_load(RES / "anchors_n2.json")
    assert max(r["rel_err"] for r in anc["T1"]) < 1e-12
    assert anc["T2"]["zero_of_trphi2_audit"] == pytest.approx(4.204650425067124, abs=1e-11)
    assert anc["T3"]["total"] == "5/4"
    assert anc["T4"][1]["rel_dev"] < 1e-10 and anc["T5"][1]["rel_dev"] < 1e-4
    assert build_handoff.check_exact()["eq_4_53_without_C12_reproduces_4_54"]


def test_exact_residue_ledgers():
    res = strict_load(RES / "residues.json")
    want = {"2": "5/4", "3": "10/9", "4": "21/16"}
    for n, tot in want.items():
        assert res["default"][n]["total"] == tot and res["default"][n]["match"]
    assert res["default"]["4"]["sectors"]["(1,1,1,1)"] == "21559315153/280985600000"
    assert res["default"]["4"]["sectors"]["(2,2)"] == "23375021/89915392"
    assert res["sensitivity"]["N4(1,1,1,1)"]["n_choices"] == 768
    assert all(len(v["distinct_values"]) == 1 for v in res["sensitivity"].values())
    rich = [r["rel_dev"] for v in res["deformation"].values() for r in v["rows"] if r["eps"].startswith("richardson")]
    assert max(rich) < 1e-12
    high = strict_load(RES / "residues_high.json")
    assert high["N5"]["total"] == "26/25" and high["N5"]["match"]
    assert all(a["equal_default"] for alts in high["N5"]["alt_coordinates"].values() for a in alts)
    if high["N6"].get("complete"):
        assert high["N6"]["total"] == "25/18" and high["N6"]["match"]
    fresh = {k: v.re if isinstance(v, R.GQ) else v for k, v in R.all_sectors(4).items()}
    assert {k: f"{x.numerator}/{x.denominator}" for k, x in fresh.items()} == res["default"]["4"]["sectors"]


def test_common_mode_mutation_table():
    mut = strict_load(RES / "mutations.json")["results"]
    base = mut["M0_baseline"]
    assert not base["caught_by_17D_independent_checks"] and base["D4_max_rel_dev_sectors_vs_audit"] < 1e-9
    for n in ("M1_J_range_upper_plus1_shared", "M2_exponent_swap_3_1", "M3_h_without_1_over_a"):
        assert mut[n]["caught_by_17D_independent_checks"] and mut[n]["D4_flags_at_1e-6"]
    for n in ("M4_kfactorial_for_prod_n_factorial_in_coefficient", "M5_jacobian_8_once_not_per_modulus",
              "M6_chamber_reflection_factor_dropped", "M7_pair_uses_2J_for_J", "M8_Q_weight_mean_not_product"):
        assert not mut[n]["caught_by_17D_independent_checks"] and mut[n]["D4_flags_at_1e-6"], n


def test_track17d_rerun_and_hygiene_ledgers():
    rr = strict_load(RES / "track17d_rerun.json")
    assert rr["pytest_counts"] == {"passed": 18} and rr["pytest_exit"] == 0
    assert rr["lean_theorems"] == 10 and rr["lean_axioms"] == [] and rr["lean_mutations_rejected"] == 3
    assert rr["lean_results_reproduced_byte_identical"] and rr["mirror_identical_to_commit"] and rr["clone_clean_after"]
    assert rr["ancestry_exit_codes"] == {"35f67a9": 0, "c3c4dca": 1, "a0a5f68": 1, "417c8be": 1}
    jm = strict_load(RES / "json_mutations_17d.json")
    assert len(jm["mutations"]) >= 3 and all(m["caught"] for m in jm["mutations"]) and jm["clone_restored_clean"]
    hyg = strict_load(RES / "hygiene_17d.json")
    assert hyg["files_with_control_bytes"] == ["report.md"]
    assert hyg["files"]["report.md"]["control_counts"] == {"BS": 1, "FF": 8, "CR": 4}
    assert hyg["files"]["report.md"]["spans_with_backslash"] == 0


def test_lean_certificate_live():
    stored = strict_load(RES / "lean_results.json")
    live = lean_checks_x17d.run()
    for key in ("compiler_exit", "theorems", "axioms", "warnings", "errors", "sorry", "native_decide", "imports"):
        assert live[key] == stored[key], key
    assert live["compiler_exit"] == 0 and live["warnings"] == 0 and live["sorry"] == 0 and live["native_decide"] == 0
    assert live["imports"] == ["Init"] and live["axioms_allowed"] and live["all_theorems_axiom_checked"]
    assert sum(m["rejected_inside_theorem"] for m in live["mutations"]) == len(live["mutations"]) >= 3
    assert "4.36.0" in live["version"]


# ---------------------------------------------------------------- handoff

def _leaves(node, loc=()):
    if isinstance(node, dict):
        for k, v in node.items():
            yield from _leaves(v, (*loc, k))
    elif isinstance(node, list):
        for i, v in enumerate(node):
            yield from _leaves(v, (*loc, i))
    else:
        yield loc


def test_handoff_matches_ledgers_and_every_field_is_guarded():
    data = strict_load(ROOT / "x17d_handoff.json")
    expected = build_handoff.build()
    canon = lambda d: json.dumps(d, sort_keys=True, allow_nan=False)  # noqa: E731
    assert canon(data) == canon(expected)
    assert data["verdict_on_17d_pass"] == "CONFIRMED" and data["gpu_eligible"] is False
    assert data["remote_spend_usd"] == 0 and not data["pushed"] and not data["pull_request"]
    assert data["severity_tally"]["CRITICAL"] == 0 and data["severity_tally"]["MAJOR"] == 0
    n = 0
    for loc in _leaves(data):
        m = copy.deepcopy(data)
        node = m
        for k in loc[:-1]:
            node = node[k]
        node[loc[-1]] = "__altered__"
        assert canon(m) != canon(expected), loc
        n += 1
    assert n > 100


def test_report_tally_matches_handoff():
    data = strict_load(ROOT / "x17d_handoff.json")
    t = data["severity_tally"]
    text = (ROOT / "report.md").read_text()
    line = (f"CRITICAL {t['CRITICAL']} / MAJOR {t['MAJOR']} / MINOR {t['MINOR']} / "
            f"VERIFIED_PASS {t['VERIFIED_PASS']} / OPEN {t['OPEN']}")
    assert line in text
    for f in data["findings"]:
        assert f"| {f['id']} |" in text and f["severity"] in text
