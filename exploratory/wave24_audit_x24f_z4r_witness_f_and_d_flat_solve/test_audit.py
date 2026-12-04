"""Audit X24F tests: handoff fields (one mutation per field), grade-flip test, exact recomputation
of the key facts, Lean status, provenance and hygiene.  Run with
`python3 -B -m pytest -p no:cacheprovider -W error -v` (0 failed, 0 skipped, 0 warnings)."""
import copy
import hashlib
import json
import math
import os
import re
import subprocess
import sys

import pytest

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "engine"))

import handoff as H  # noqa: E402
import verdict as V  # noqa: E402

TOKEN = chr(111) + chr(114) + chr(120)


def read_json(rel):
    with open(os.path.join(HERE, rel), encoding="utf-8") as fh:
        return json.load(fh)


def leaves(d, prefix=()):
    if isinstance(d, dict):
        for k, v in d.items():
            yield from leaves(v, prefix + (k,))
    else:
        yield prefix, d


def check_handoff(h):
    """List of leaf paths where h differs from the handoff recomputed from the outputs."""
    ref = H.make_handoff()
    bad = []
    got = dict(leaves(h))
    for p, v in leaves(ref):
        if p == ("cpu_core_hours",) and p in got and isinstance(got[p], float):
            # The log gains the handoff's own line (and later pytest lines) after it is written.
            if not (0.0 <= v - got[p] <= 0.001):
                bad.append(p)
        elif p not in got or got[p] != v:
            bad.append(p)
    for p in got:
        if p not in dict(leaves(ref)):
            bad.append(p)
    return bad


HANDOFF = read_json("wave24_handoff.json")
PATHS = [p for p, _ in leaves(HANDOFF)]


def test_handoff_replays():
    assert check_handoff(HANDOFF) == []


def mutate(v):
    if isinstance(v, bool):
        return not v
    if isinstance(v, int):
        return v + 1
    if isinstance(v, float):
        return v + 1.0
    if isinstance(v, str):
        return v + "x"
    if isinstance(v, list):
        return v + ["x"]
    if v is None:
        return 0
    raise TypeError(type(v))


@pytest.mark.parametrize("path", PATHS, ids=["/".join(p) for p in PATHS])
def test_handoff_field_mutation(path):
    h = copy.deepcopy(HANDOFF)
    d = h
    for k in path[:-1]:
        d = d[k]
    d[path[-1]] = mutate(d[path[-1]])
    assert path in check_handoff(h)


# ------------------------------------------------------------------ erratum 51: grade-flip tests
def test_verdict_from_grades():
    g = read_json("grades.json")
    sc = V.score(g)
    assert sc["V1"] == HANDOFF["verdict"]["V1"] == V.V1_SCOPE
    assert sc["V2"] == HANDOFF["verdict"]["V2"] == V.V2_PLAUS
    assert sc["recommendation"] == HANDOFF["verdict"]["recommendation"] == V.REC_B


def test_grade_flips():
    g = read_json("grades.json")
    base = V.score(g)
    flips = [
        (("model", "v1_incidence_independent"), "FAIL", "V1", V.V1_NOT),
        (("model", "v1_string_relations"), "PASS", "V1", V.V1_CERT),
        (("model", "v1_all_order_deficit"), 0, "V1", V.V1_NOT),
        (("model", "preflight_route_published"), "YES", "V2", V.V2_ROUTE),
        (("model", "v2_single_trilinear_rows"), 0, "V2", V.V2_OPEN),
        (("model", "preflight_route_published"), "YES", "recommendation", V.REC_A),
        (("model", "v1_incidence_independent"), "FAIL", "recommendation", V.REC_A),
    ]
    for (sec, key), val, out, want in flips:
        g2 = copy.deepcopy(g)
        g2[sec][key] = val
        sc = V.score(g2)
        assert sc[out] == want != base[out] or (out == "V1" and want == V.V1_CERT and sc[out] == want)
    g3 = copy.deepcopy(g)
    g3["findings"]["F3"]["claim_holds"] = "PASS"
    assert V.score(g3)["severity"]["F3"] == "VERIFIED_PASS" != base["severity"]["F3"]
    g4 = copy.deepcopy(g)
    g4["findings"]["F3"]["changes_verdict"] = "YES"
    assert V.score(g4)["severity"]["F3"] == "CRITICAL"


def test_tally_matches_findings_tsv():
    with open(os.path.join(HERE, "findings.tsv"), encoding="utf-8") as fh:
        rows = [ln.rstrip("\n").split("\t") for ln in fh][1:]
    sev = {r[0]: r[4] for r in rows}
    assert sev == HANDOFF["severity"]
    for s in V.SEVERITIES:
        assert HANDOFF["tally"][s] == sum(1 for v in sev.values() if v == s)


# ------------------------------------------------------------------ exact recomputation
def test_counts_recomputed():
    import fixed_space as FS
    c = FS.counts()
    assert (c["R0_components"], c["R2_components"], c["orbit_dim_at_witness"], c["equations"],
            c["moduli_V1"], c["moduli_V2"]) == (28, 18, 13, 16, 15, 21)
    assert c["generator_classes_with_R2_entries"] == ["root"]
    assert [s["factor"] for s in c["ward_generators_structural"]] == ["SLOT5", "SLOT5"]


def test_phib2_all_minimal_dressings():
    import probe_v1 as P1
    st = P1.S()
    ci = next(i for i, c in enumerate(st["cores"]) if c["gen"] == ("phib2",))
    core = st["cores"][ci]
    n = P1.min_dressing(core)
    assert sum(n) == 11
    sols, cap = P1.enumerate_dressings(core, 11)
    assert not cap and len(sols) == 4
    exps = {P1.term_rows(core, s)[("phib2", 0)][0] for s in sols}
    assert len(exps) == 4
    assert all(P1.rule5(P1.term_fields(core, s))[0] for s in sols)
    for s in sols:
        c2, n2, sg = P1.sigma_term(ci, s)
        assert c2 == ci and n2 in sols and n2 != s and sg == -1


def test_lattice_ranks():
    import probe_v1 as P1
    lf = P1.lattice_facts()
    assert (lf["exact_rank"], lf["lambda0_rank"], lf["image_rank"], lf["torus_rank"], lf["invariant_rank"]) == \
        (8, 19, 15, 11, 15)
    pos = P1.positive_neutral()
    assert min(pos) >= 1 and P1.neutral(pos)


def test_rule5_examples():
    import probe_v1 as P1
    assert not P1.rule5(["phib4", "phi1", "phi2", "phi2", "phi6"])[0]      # untwisted quintic, Eq. 3.30
    assert P1.rule5(["phib4", "phi2", "phi6"])[0]                           # U1 U2 U3 trilinear
    assert not P1.rule5(["x1", "xb4", "phi11", "phi1", "phi2"])[0]          # W031: plane 1, t = 2
    assert P1.rule5(["x1", "xb4", "phi11"])[0]


def test_v1_output_consistency():
    v1 = read_json("outputs/v1_probe.json")
    assert v1["truncation"]["order_le4_match"] and v1["truncation"]["order_le4_terms"] == 49
    assert v1["truncation"]["24F_above4_in_tie_set"]
    assert v1["exponent_ranks"]["block11_24F"] == 5
    assert set(sum(v1["coefficient_rank"]["independent"].values(), [])) == {16}


def test_w043_sigma_odd_and_v2_rows():
    """W043 (x3 x4 x5 core, minimal Rule-5 dressing) maps to minus itself under D4, so it vanishes;
    the V2 row table must skip it, and every single-trilinear row has a T/U term only above degree 3."""
    import probe_v1 as P1
    import probe_v2 as P2
    st = P1.S()
    ci = next(i for i, c in enumerate(st["cores"]) if c["gen"] == ("x3", "x4", "x5"))
    n = P1.min_rule5_dressing(st["cores"][ci])
    assert P2.sigma_odd_self(ci, n)
    v2 = read_json("outputs/v2_probe.json")
    assert v2["rows"]["x3[0]"]["sigma_odd_skipped"]
    for r in v2["rows_single_trilinear_leading"]:
        d = v2["rows"][r]
        assert d["leading_degree"] == 3 and not d["leading_moduli_planes"]
        assert d["first_tu_term"]["degree"] > 3 and d["first_tu_term"]["moduli_planes"]


def test_dflat_exact():
    import probe_v2 as P2
    d = P2.dflat_exact()
    assert d["witness_cartan_residual_zero"] and d["aligned_cartan_residual_zero"]
    assert d["aligned_offdiag_zero"] and d["chart_norms_all_positive"] and d["n_chart"] == 26


# ------------------------------------------------------------------ Lean
def test_lean_status():
    st = read_json("outputs/lean_status.json")
    assert st["exit"] == 0 and st["warnings"] == 0 and st["errors"] == 0
    assert not st["sorry"] and not st["native_decide"] and st["axioms_ok"]
    assert st["imports"] == []
    assert st["live_mutations"] == len(st["mutations"]) >= 3


def test_lean_source_matches_generator():
    with open(os.path.join(HERE, "lean", "Checks.lean"), encoding="utf-8") as fh:
        src = fh.read()
    st = read_json("outputs/lean_status.json")
    assert len(re.findall(r"^theorem ", src, re.M)) == st["theorems"]
    data = read_json("outputs/lean_data.json")
    assert data["minor_det"] != 0 and data["torus_minor_det"] != 0
    assert "def dressW019 : List Nat := [%s]" % ", ".join(map(str, data["w019"])) in src


# ------------------------------------------------------------------ provenance and hygiene
def test_engine_provenance():
    with open(os.path.join(HERE, "engine", "PROVENANCE.md"), encoding="utf-8") as fh:
        rows = [ln for ln in fh if ln.startswith("| ")]
    seen = 0
    for ln in rows:
        parts = [p.strip() for p in ln.strip().strip("|").split("|")]
        if len(parts) != 3 or len(parts[2]) != 64:
            continue
        with open(os.path.join(HERE, "engine", parts[0]), "rb") as fh:
            assert hashlib.sha256(fh.read()).hexdigest() == parts[2], parts[0]
        seen += 1
    assert seen == 10


def all_files():
    for root, dirs, files in os.walk(HERE):
        dirs[:] = [d for d in dirs if d != "__pycache__"]
        for fn in files:
            if not fn.endswith(".pyc"):
                yield os.path.join(root, fn)


def test_banned_token_absent():
    for p in all_files():
        rel = os.path.relpath(p, HERE)
        assert TOKEN not in rel.lower(), rel
        with open(p, "rb") as fh:
            assert TOKEN.encode() not in fh.read().lower(), rel


def test_no_imports_of_track_code():
    for p in all_files():
        if p.endswith(".py"):
            with open(p, encoding="utf-8") as fh:
                src = fh.read()
            needle = "wave24_" + "track24f"  # split so this file does not match itself
            assert needle not in src or os.path.basename(p) in ("probe_v1.py", "replay_24f.py"), p
            for mod in ("algebra", "solver", "controls", "freeze_terms", "mass", "model "):
                assert not re.search(r"^\s*(from|import) %s\b" % mod.strip(), src, re.M), (p, mod)


def test_json_strict():
    for p in all_files():
        if p.endswith(".json"):
            with open(p, encoding="utf-8") as fh:
                txt = fh.read()
            json.loads(txt, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))


def test_decisions_unique_and_report_sections():
    with open(os.path.join(HERE, "decisions.tsv"), encoding="utf-8") as fh:
        rows = [ln.rstrip("\n") for ln in fh if ln.strip()]
    assert len(rows) == len(set(rows)) and len(rows) > 5
    ids = [r.split("\t")[0] for r in rows[1:]]
    assert len(ids) == len(set(ids))
    with open(os.path.join(HERE, "report.md"), encoding="utf-8") as fh:
        rep = fh.read()
    assert rep.count("## Honest Open Limits") == 1
    for fid in HANDOFF["severity"]:
        assert fid in rep, fid


def test_figure_arial_and_dpi():
    pdf = os.path.join(HERE, "figures", "exponent_ranks.pdf")
    out = subprocess.check_output(["/opt/homebrew/bin/pdffonts", pdf], text=True)
    fonts = {ln.split()[0].split("+")[-1] for ln in out.splitlines()[2:] if ln.strip()}
    assert fonts and fonts <= {"ArialMT", "Arial-BoldMT"}, fonts
    from PIL import Image
    with Image.open(os.path.join(HERE, "figures", "exponent_ranks.png")) as im:
        assert [round(float(x)) for x in im.info["dpi"]] == [300, 300]


def test_cpu_budget():
    assert HANDOFF["cpu_core_hours"] < 5.0
    assert HANDOFF["spend_usd"] == 0 and HANDOFF["pushed"] is False
    assert math.isfinite(HANDOFF["cpu_core_hours"])
