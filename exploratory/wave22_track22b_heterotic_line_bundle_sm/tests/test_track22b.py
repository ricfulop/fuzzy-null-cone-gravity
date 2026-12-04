"""Track 22B test suite: hygiene contract, Lean certificates and live mutations, handoff consistency,
headline numbers and direct recomputations.

  uv run --isolated --no-project --with pytest==8.3.3 python -m pytest -p no:cacheprovider -W error -v
"""
from __future__ import annotations

import copy
import json
import os
import re
import struct
import subprocess
import sys

sys.dont_write_bytecode = True
import pytest  # noqa: E402

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)

import handoff  # noqa: E402
import reproduce  # noqa: E402
from candidates import AGLP_7862_Z2Z2, BCL_V0  # noqa: E402
from selection import classify_ops, instanton_lattice_rows, lattice, operator_instances, tier_a  # noqa: E402
from spectrum import c2_matter, downstairs, required_bundles, totals  # noqa: E402

LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
PDFFONTS = "/opt/homebrew/bin/pdffonts"
BANNED = bytes([111, 114, 120])
TEXT_EXT = (".py", ".md", ".tsv", ".json", ".lean", ".txt")
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def rd(rel, mode="r"):
    with open(os.path.join(HERE, rel), mode) as fh:
        return fh.read()


def jl(rel):
    with open(os.path.join(HERE, rel)) as fh:
        return json.load(fh)


def all_files():
    out = []
    for root, dirs, files in os.walk(HERE):
        dirs[:] = [d for d in dirs if d != "__pycache__"]
        for f in files:
            if f.endswith(".pyc"):
                continue
            out.append(os.path.relpath(os.path.join(root, f), HERE))
    return sorted(out)


@pytest.fixture(scope="session", autouse=True)
def cleanup_bytecode():
    yield
    for root, dirs, files in os.walk(HERE, topdown=False):
        for f in files:
            if f.endswith(".pyc"):
                os.remove(os.path.join(root, f))
        if os.path.basename(root) == "__pycache__":
            os.rmdir(root)


# ------------------------------------------------------------------ hygiene
def test_banned_token_absent_from_contents_and_paths():
    hits = []
    for rel in all_files():
        if BANNED in rel.lower().encode():
            hits.append(("path", rel))
        if BANNED in rd(rel, "rb").lower():
            hits.append(("content", rel))
    assert not hits, hits


def test_json_strict_rfc8259():
    def bad_constant(x):
        raise ValueError("non-finite constant " + x)

    n = 0
    for rel in all_files():
        if rel.endswith(".json"):
            json.loads(rd(rel), parse_constant=bad_constant)
            n += 1
    assert n >= 15


def test_control_bytes_absent():
    bad = []
    for rel in all_files():
        if rel.endswith(TEXT_EXT):
            raw = rd(rel, "rb")
            if any(b < 32 and b not in (9, 10) or b == 127 for b in raw):
                bad.append(rel)
    assert not bad, bad


def test_decisions_tsv_unique_rows_and_ids():
    lines = rd("decisions.tsv").rstrip("\n").split("\n")
    assert lines[0].split("\t") == ["id", "date", "stage", "decision", "reason"]
    rows = lines[1:]
    assert len(rows) == len(set(rows))
    ids = [r.split("\t")[0] for r in rows]
    assert len(ids) == len(set(ids))
    assert all(len(r.split("\t")) == 5 for r in rows)
    for needed in ("D05", "D06", "A01", "A02", "A03", "A04", "C01"):
        assert needed in ids


def png_dpi(rel):
    raw = rd(rel, "rb")
    assert raw[:8] == b"\x89PNG\r\n\x1a\n"
    i = 8
    while i < len(raw):
        n = struct.unpack(">I", raw[i:i + 4])[0]
        typ = raw[i + 4:i + 8]
        if typ == b"pHYs":
            x, y, unit = struct.unpack(">IIB", raw[i + 8:i + 17])
            return x, y, unit
        i += 12 + n
    return None


def test_figures_arial_300dpi_png_and_pdf():
    figs = sorted(f for f in os.listdir(os.path.join(HERE, "figures")))
    stems = {os.path.splitext(f)[0] for f in figs}
    assert len(stems) == 2
    for s in stems:
        assert f"{s}.png" in figs and f"{s}.pdf" in figs
        x, y, unit = png_dpi(f"figures/{s}.png")
        assert unit == 1 and abs(x - 11811) <= 1 and abs(y - 11811) <= 1   # 300 dpi in px/m
        out = subprocess.run([PDFFONTS, os.path.join(HERE, "figures", f"{s}.pdf")], capture_output=True, text=True)
        names = {ln.split()[0].split("+")[-1] for ln in out.stdout.splitlines()[2:] if ln.strip()}
        assert names and names <= {"ArialMT", "Arial-BoldMT"}, names
    assert "$" not in rd("figures.py")


def test_report_contract():
    rep = rd("report.md")
    for label in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"):
        assert label in rep
    heads = [ln for ln in rep.splitlines() if ln.startswith("## ")]
    assert heads[-1].strip() == "## Honest Open Limits"
    assert "Certified" in rep and "Numerical" in rep
    assert "Link 3" in rep and "HOLD" in rep
    for task in ("Task 0", "Task 1", "Task 2", "Task 3", "Task 4", "Task 5", "Task 6"):
        assert task in rep


# ------------------------------------------------------------------ Lean
def strip_lean_comments(text):
    text = re.sub(r"/-.*?-/", "", text, flags=re.S)
    return re.sub(r"--[^\n]*", "", text)


def lean_run(source):
    env = dict(os.environ, ELAN_OFFLINE="1")
    proc = subprocess.run([LEAN, "--stdin"], input=source, capture_output=True, text=True, env=env,
                          cwd=os.path.join(HERE, "lean"))
    return proc.returncode, proc.stdout + proc.stderr


@pytest.fixture(scope="module")
def lean_source():
    return rd("lean/TQ22B.lean")


def test_lean_compiles_clean_with_standard_axioms(lean_source):
    code, log = lean_run(lean_source)
    assert code == 0, log[:3000]
    assert ": warning" not in log and ": error" not in log
    body = strip_lean_comments(lean_source)
    assert "sorry" not in body and "native_decide" not in body and "admit" not in body
    deps = re.findall(r"depends on axioms: \[([^\]]*)\]", log)
    assert deps
    for d in deps:
        assert {a.strip() for a in d.split(",")} <= ALLOWED_AXIOMS
    n_print = lean_source.count("#print axioms")
    assert n_print == len(deps) + log.count("does not depend on any axioms")
    lc = jl("results/lean_certificates.json")
    import hashlib
    assert lc["sha256_lean"] == hashlib.sha256(lean_source.encode()).hexdigest()
    assert lc["exit_code"] == 0 and lc["n_warnings"] == 0 and lc["axioms_ok"]
    assert lean_source.startswith(rd("lean/TQ22B_core.lean").rstrip()[: -len("end TQ22B")])


MUTATIONS = [
    ("index of m1", "indexV m1 = -12", "indexV m1 = -11"),
    ("algebraic polystability point", "def tAlg : List Q7 := [⟨1, 0⟩, ⟨1, 0⟩, ⟨2, 1⟩, ⟨2, 1⟩]",
     "def tAlg : List Q7 := [⟨1, 0⟩, ⟨1, 0⟩, ⟨3, 1⟩, ⟨3, 1⟩]"),
    ("C2 Higgs count", "tot fs 3 1 == 1", "tot fs 3 1 == 2"),
    ("intersection numbers", "then 2 else 0", "then 3 else 0"),
    ("monad VEV set (remnant / allowed operators)", "def vevsNA : List V5 := [⟨-1, 1, 0, 0, 0⟩, ⟨-1, 0, 0, 1, 0⟩, ⟨0, 0, -1, 1, 0⟩]",
     "def vevsNA : List V5 := [⟨-1, 1, 0, 0, 0⟩, ⟨-1, 0, 0, 1, 0⟩, ⟨0, 0, 1, -1, 0⟩]"),
]


@pytest.mark.parametrize("name,old,new", MUTATIONS, ids=[m[0] for m in MUTATIONS])
def test_lean_mutation_is_live(lean_source, name, old, new):
    assert lean_source.count(old) == 1, name
    code, log = lean_run(lean_source.replace(old, new))
    assert code != 0 and "error" in log, name


# ------------------------------------------------------------------ handoff consistency
def leaves(d, path=()):
    if isinstance(d, dict):
        for k, v in d.items():
            yield from leaves(v, path + (k,))
    elif isinstance(d, list):
        for i, v in enumerate(d):
            yield from leaves(v, path + (i,))
    else:
        yield path


def setp(d, path, value):
    for p in path[:-1]:
        d = d[p]
    d[path[-1]] = value


def getp(d, path):
    for p in path:
        d = d[p]
    return d


def alter(v):
    if isinstance(v, bool):
        return not v
    if isinstance(v, int):
        return v + 1
    if isinstance(v, float):
        return v + 0.5
    if v is None:
        return 0
    return str(v) + "x"


def test_handoff_matches_rebuild_and_seal():
    disk = jl("handoff_22b.json")
    assert disk == handoff.build()
    assert disk["seal_sha256"] == handoff.seal_of(disk)


def test_every_handoff_field_is_guarded():
    """Altering any single serialized field breaks both the seal and the field-by-field rebuild."""
    disk = jl("handoff_22b.json")
    fresh = handoff.build()
    paths = list(leaves(disk))
    assert len(paths) > 150
    for path in paths:
        tampered = copy.deepcopy(disk)
        setp(tampered, path, alter(getp(tampered, path)))
        assert handoff.seal_of(tampered) != tampered["seal_sha256"], path
        assert getp(tampered, path) != getp(fresh, path), path


def test_handoff_headline_values():
    d = jl("handoff_22b.json")
    assert d["recommendation"] == "HOLD" and d["best_candidate"] == "bcl_na"
    assert d["remote_spend_usd"] == 0 and d["pushed"] is False and d["pr_opened"] is False
    c = d["candidates"]
    for m in ("m1", "m2", "m4", "m5", "m7", "m8", "bcl_v0"):
        assert c[m]["C2"] == "PASS" and c[m]["n_c2_pass_configs"] == 192 and c[m]["n_configs"] == 768
    for m in ("m3", "m6", "m9", "m10"):
        assert c[m]["C2"] == "FAIL" and c[m]["configs_triplet_free_NH2"] == 48
    for m in ("m2", "m5", "m8", "bcl_v0"):
        assert c[m]["C4_tier_A"].startswith("PASS (frozen")
    for m in ("m1", "m4", "m7"):
        assert c[m]["C4_tier_A"] == "STOP"
    assert c["m7"]["real_proton"] == "FAIL"
    assert c["m8"]["theta_broken_tier_A_pass"] == 1 and c["m8"]["theta_broken_dflat_fflat_vacua"] == 20
    assert c["m8"]["theta_broken_yukawa_exact"] == {"Yu": 0, "Yd": 0}
    for m in ("m1", "m2", "m4", "m5", "m7", "bcl_v0"):
        assert c[m]["theta_broken_tier_A_pass"] == 0
    na = c["bcl_na"]
    assert na["C4_tier_A"] == "STOP" and na["remnant"] == {"continuous_u1": 0, "finite_invariant_factors": [5]}
    assert na["matter_parity_exact"] is False and na["n_nu_c"] == 3
    assert na["anomaly_free_UX"] and na["anomaly_free_BL"] and na["UX_instanton_charges"] == [-5, 0, 5]
    lam = na["lambda_min_at_msquark_1TeV_cutoff_1e16"]
    assert lam["sigma_plus"]["binding"] == pytest.approx(13.8155, abs=1e-4)
    assert lam["sigma_minus"]["binding"] == pytest.approx(4.6052, abs=1e-4)
    assert lam["sigma_plus"]["dim4"] == pytest.approx(12.1867, abs=1e-4)
    assert lam["sigma_minus"]["dim4"] == pytest.approx(4.0622, abs=1e-4)
    t = na["C3_C4_tension"]
    assert t["Yd_charges_all_shared_with_QQQL"]
    assert t["by_sign_convention"]["sigma_plus"]["log10_max_Yd_entry"] == pytest.approx(-10.0, abs=1e-4)
    assert na["yukawa_pert_ranks"] == {"Yu": 2, "Yd": 0}
    assert d["paper_comparison"] == {"bcl_eq_4_22": True, "bcl_eq_5_9": True}
    assert d["cohomology"] == {"n_bundles": 209, "rank_stability_runs_agree": True,
                               "independent_xcheck_agree": True, "reachability_pass": True}
    assert d["geometry"]["free_action"] and d["geometry"]["smooth"]
    assert d["lean"]["n_warnings"] == 0 and d["lean"]["axioms_ok"] and d["lean"]["n_theorems_listed"] >= 50


# ------------------------------------------------------------------ direct recomputation
def e1(k):
    return sum(k)


def e3(k):
    a, b, c, d = k
    return a * b * c + a * b * d + a * c * d + b * c * d


def kappa(t):
    a, b, c, d = t
    return (4 * (b * c + b * d + c * d), 4 * (a * c + a * d + c * d), 4 * (a * b + a * d + b * d),
            4 * (a * b + a * c + b * c))


def test_topology_index_and_slopes_recomputed():
    tp = jl("results/tasks12.json")["topology"]
    assert (tp["h11_down"], tp["h21_down"], tp["chi_down"], tp["h21_up"], tp["chi_up"]) == (4, 20, -32, 68, -128)
    models = dict(AGLP_7862_Z2Z2, bcl=BCL_V0)
    for m, ks in models.items():
        assert [sum(k[i] for k in ks) for i in range(4)] == [0, 0, 0, 0]
        assert sum(2 * e3(k) + 2 * e1(k) for k in ks) == -12
    for m in ("m1", "m2", "m3", "m6", "m7", "m8", "m10", "bcl"):
        K = kappa((1, 1, 1, 1))
        assert all(sum(x * y for x, y in zip(k, K)) == 0 for k in models[m])
    # m4/m5/m9: (c - 2a)^2 = 7 a^2 has no rational solution; the algebraic point is c = (2 + sqrt7) a
    for a in range(1, 60):
        for c in range(1, 300):
            assert c * c - 4 * a * c - 3 * a * a != 0


def test_published_bcl_spectrum_recomputed_from_table():
    tab = jl("results/cohomology_exact.json")["table"]
    labels = required_bundles(BCL_V0)
    table = {}
    for lab, k in labels.items():
        ent = tab[",".join(str(x) for x in k)]["chars"]
        table[lab] = {tuple(int(x) for x in c.split(",")): v for c, v in ent.items()}
    fields = downstairs(table, [(0, 0)] * 5, (0, 1))
    tot = totals(fields)
    assert c2_matter(fields)[0] == "PASS"
    assert tot == {"10:Q": 3, "10:u": 3, "10:e": 3, "5b:T": 3, "5b:D": 4, "5:D": 1, "1:S": 15}
    # Mutation: one extra h^1 in the trivial character of L2 adds a u and an e; C2 must FAIL
    mutated = copy.deepcopy(table)
    mutated[("10", 1)][(0, 0)][1] += 1
    verdict, reasons = c2_matter(downstairs(mutated, [(0, 0)] * 5, (0, 1)))
    assert verdict == "FAIL" and "n10:u=4" in reasons and "n10:e=4" in reasons


def test_c2_classifier_mutation_detected():
    scan = jl("results/scan.json")
    fields = copy.deepcopy(scan["bcl_v0"]["published_config"]["fields"])
    assert c2_matter(fields)[0] == "PASS"
    for f in fields:
        if f["kind"] == "5" and f["component"] == "D":
            f["mult"] += 1
    verdict, reasons = c2_matter(fields)
    assert verdict == "FAIL" and "N_H=2" in reasons


def test_tier_a_flips_when_a_theta_breaking_vev_is_added():
    scan = jl("results/scan.json")
    fields = scan["bcl_v0"]["published_config"]["fields"]
    ks = BCL_V0
    from selection import anomaly_vector
    gens = instanton_lattice_rows(ks) + [anomaly_vector(fields)]
    ops = operator_instances(fields, (0, 1, 0, 1, 0))
    assert tier_a(classify_ops(ops, (), lattice(gens)))[0] == "PASS"
    vev = [(-1, 1, 0, 0, 0), (0, 1, -1, 0, 0)]          # one theta-negative and one theta-positive singlet
    assert tier_a(classify_ops(ops, tuple(vev), lattice(gens + vev)))[0] == "STOP"


def test_reachability_and_cross_checks():
    r = jl("results/reachability.json")
    assert r["all_reachability_checks_pass"] is True
    assert r["bott_pn"] == {"cases": 54, "mismatches": []} and r["kunneth_p1p1"] == {"cases": 169, "mismatches": []}
    x = jl("results/xcheck_independent.json")
    assert x["agree"] and x["n_bundles"] == 209 and not x["mismatches"]
    pc = jl("results/paper_comparison.json")
    assert pc["bcl_eq_4_22"]["all_agree"] and pc["bcl_eq_5_9"]["all_agree"]
    assert pc["bcl_eq_5_9"]["n_singlets_ours"] == 15


def test_outputs_match_reproduction_manifest():
    assert reproduce.verify()
