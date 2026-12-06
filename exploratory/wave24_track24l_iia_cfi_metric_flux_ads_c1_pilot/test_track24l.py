"""Track 24L tests: hygiene, independent headline recomputation, per-field handoff mutations,
grade-flip (erratum 51), reachability, controls and live Lean mutations.

Run: pytest -p no:cacheprovider -W error -v
"""
import copy
import hashlib
import json
import os
import re
import subprocess

import mpmath as mp
import pytest
import sympy as sp

import common
import cfi_model as cm
import geometry
import sugra
import vacuum
import verdict as vd

HERE = common.HERE
BANNED = bytes([111, 114, 120])
GATE_SHA256 = "ec6dbf9fd07fbe6857efbdd525b1bf8eb61ec61c313b8540dc1dbc30d7c047f2"
GATE_COMMIT = "32fd56f2612167506efc622fb2cdf76da53c1f23"
BRANCH = "research/wave24-track24l-iia-cfi-metric-flux-ads-c1-pilot-2026-12-04"
TEXT_EXT = (".md", ".tsv", ".json", ".py", ".lean", ".txt")


@pytest.fixture(scope="session", autouse=True)
def _cleanup_bytecode():
    yield
    for root, dirs, files in os.walk(HERE, topdown=False):
        for f in files:
            if f.endswith(".pyc"):
                os.remove(os.path.join(root, f))
        if os.path.basename(root) == "__pycache__":
            os.rmdir(root)


def _strict_constant(c):
    raise ValueError("non-finite JSON constant " + c)


def load(name):
    with open(common.path(name), encoding="utf-8") as f:
        return json.load(f, parse_constant=_strict_constant)


def folder_files():
    out = []
    for root, dirs, files in os.walk(HERE):
        dirs[:] = [d for d in dirs if d != "__pycache__"]
        for f in files:
            if f.endswith(".pyc"):
                continue
            out.append(os.path.join(root, f))
    return sorted(out)


# ------------------------------------------------------------------ hygiene

def test_banned_token_in_files_and_paths():
    for p in folder_files():
        rel = os.path.relpath(p, HERE)
        assert BANNED.decode() not in rel.lower(), rel
        with open(p, "rb") as f:
            assert BANNED not in f.read().lower(), rel


def test_banned_token_in_commit_messages():
    out = subprocess.run(["git", "log", "-3", "--format=%B"], cwd=HERE, capture_output=True, text=True).stdout
    assert BANNED.decode() not in out.lower()


def test_json_strict():
    for p in folder_files():
        if p.endswith(".json"):
            obj = load(os.path.basename(p))
            json.dumps(obj, allow_nan=False)


def test_control_bytes():
    for p in folder_files():
        if p.endswith(TEXT_EXT):
            with open(p, "rb") as f:
                data = f.read()
            bad = [b for b in data if (b < 0x20 and b not in (0x09, 0x0A)) or b == 0x7F]
            assert not bad, os.path.relpath(p, HERE)


def test_decisions_no_duplicates():
    with open(common.path("decisions.tsv"), encoding="utf-8") as f:
        rows = [line.rstrip("\n") for line in f if line.strip()]
    assert len(rows) == len(set(rows))
    ids = [r.split("\t")[0] for r in rows[1:]]
    assert len(ids) == len(set(ids))
    assert all(len(r.split("\t")) == 4 for r in rows)


def test_report_structure():
    with open(common.path("report.md"), encoding="utf-8") as f:
        text = f.read()
    heads = re.findall(r"^## (.+)$", text, flags=re.M)
    assert heads[-1] == "Honest Open Limits"
    for label in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"):
        assert "### " + label in text
    for task in ("0. Design gate", "1. Exact rederivation", "2. Axion and control", "3. Verdict and next step"):
        assert "| " + task in text
    assert "## Certified versus numerical" in text
    assert "RECOMMEND-NOT-PRIMARY" in text and "AXION-UNLIFTED" in text


def test_figures_arial_and_dpi():
    pdfs = [p for p in folder_files() if p.endswith(".pdf")]
    assert len(pdfs) == 2
    for p in pdfs:
        out = subprocess.run(["/opt/homebrew/bin/pdffonts", p], capture_output=True, text=True).stdout
        names = [line.split()[0] for line in out.splitlines()[2:] if line.strip()]
        assert names
        assert {n.split("+", 1)[-1] for n in names} <= {"ArialMT", "Arial-BoldMT"}
    for p in folder_files():
        if p.endswith(".png"):
            with open(p, "rb") as f:
                data = f.read()
            i = data.index(b"pHYs")
            ppm = int.from_bytes(data[i + 4:i + 8], "big")
            assert abs(ppm - 11811) <= 1
    with open(common.path("figures.py"), encoding="utf-8") as f:
        assert "$" not in f.read()


def test_design_gate_frozen():
    with open(common.path("design_gate.json"), "rb") as f:
        assert hashlib.sha256(f.read()).hexdigest() == GATE_SHA256
    log = subprocess.run(["git", "log", "--format=%H", "--", "design_gate.json"], cwd=HERE,
                         capture_output=True, text=True).stdout.split()
    assert log == [GATE_COMMIT]


def test_budget_and_load():
    with open(common.path("compute.tsv"), encoding="utf-8") as f:
        rows = [line.rstrip("\n").split("\t") for line in f][1:]
    assert rows
    cpu = [float(r[6]) for r in rows]
    assert sum(cpu) < 3 * 3600 and max(cpu) < 30 * 60
    assert all(float(r[3]) <= 16 for r in rows)


# --------------------------------------------------- independent headline numbers

def lam_indep(h, dps=50):
    mp.mp.dps = dps
    lam0 = mp.mpf(h - 2) / h
    roots = mp.polyroots([160, 186 * (lam0 - 1), 27 * (lam0 - 1) ** 2, lam0 ** 2 * (lam0 - 3)], maxsteps=300, extraprec=200)
    adm = [mp.re(r) for r in roots if abs(mp.im(r)) < mp.mpf(10) ** -30 and mp.re(r) > 1 - lam0 and mp.re(r) > 0]
    assert len(adm) == 1
    return adm[0], lam0


def point_indep(h, dps=50):
    lam, lam0 = lam_indep(h, dps)
    t = mp.sqrt(mp.mpf(15) / 16 * h ** 2 * lam * (lam + lam0 - 1))
    s = h * lam * t / 8
    u = 12 * s
    return lam, lam0, t, s, u


def gs_indep(h):
    lam, lam0, t, s, u = point_indep(h)
    return (s * u ** 3) ** mp.mpf(-0.25) * t ** mp.mpf(1.5)


def curv_indep(h):
    lam, lam0, t, s, u = point_indep(h)
    return mp.mpf(640) / (t * 2 * mp.sqrt(3)) / (24 * mp.pi ** 2)


def kk_indep(h):
    lam, lam0, t, s, u = point_indep(h)
    a, b, m, h0, c2 = 16, 4, 4, -12 * h, 2 - h
    VR = -mp.mpf(5) * b ** 3 / (72 * a * s ** 2 * t)
    V0 = -a * b ** 3 * lam0 ** 2 * (16 * lam + lam0 - 1) / (1920 * c2 ** 2 * t ** 3 * lam ** 3)
    return 6 * mp.mpf(3) / 10 * VR / V0, 60 * lam / (16 * lam + lam0 - 1)


def fermion_spectrum(h, dps=40):
    mp.mp.dps = dps
    lam, lam0 = lam_indep(h, dps)
    fl, phi, P = vacuum.point_numeric(h, lam, dps)
    model = sugra.Model(vacuum.FIELDS, [1] * 7, vacuum.W_cfi(fl))
    return model.masses_fermion(phi)[0]


def z0_indep():
    A = sp.Matrix(cm.a_matrix(cm.cfi_fluxes(8)))
    ker = A.nullspace()
    assert len(ker) == 1 and A.rank() == 3
    v = ker[0] / ker[0][0]
    return [int(x) for x in v]


def shift_symmetry_exact():
    fl = cm.cfi_fluxes(sp.Symbol("h", positive=True))
    zs = sp.symbols("a0:7")
    W = sp.expand(vacuum.W_cfi(fl)(list(zs)))
    e = sp.Symbol("e", real=True)
    sh = {zs[0]: zs[0] + sp.I * e, zs[1]: zs[1] - 4 * sp.I * e, zs[2]: zs[2] - 4 * sp.I * e, zs[3]: zs[3] - 4 * sp.I * e}
    return sp.expand(W.subs(sh, simultaneous=True) - W) == 0


def test_lambda_and_cosmo2():
    m = load("minimum.json")
    lam, _ = lam_indep(8)
    assert abs(mp.mpf(m["primary"]["lam"]) - lam) < mp.mpf(10) ** -35
    assert abs(mp.mpf(m["primary"]["V0"]) - mp.mpf(m["primary"]["V0_cosmo2"])) < mp.mpf(10) ** -35
    assert m["n_real_fterms_zero_mod_ideal"] == 14


def test_kk_formula_and_sup():
    for h in (4, 8, 96):
        r1, r2 = kk_indep(h)
        assert abs(r1 - r2) < mp.mpf(10) ** -30 and r2 < 4
    lam, d = sp.symbols("lam d", positive=True)
    assert sp.limit(60 * lam / (16 * lam - d), lam, d, "+") == 4


def test_spectrum_fermion_route_primary():
    sp_json = load("spectrum.json")
    ref = [mp.mpf(x) for x in sp_json["m2L2_fermion_primary"]]
    new = fermion_spectrum(8)
    assert max(abs(x - y) for x, y in zip(ref, new)) < mp.mpf(10) ** -30
    assert sum(1 for x in new if abs(x) < mp.mpf(10) ** -25) == 1
    assert abs(min(new) + 2) < mp.mpf(10) ** -30


def test_zero_mode_exact_and_kernel():
    assert shift_symmetry_exact()
    assert z0_indep() == [1, -4, -4, -4]


def test_consistency_checks_recomputed():
    for h in common.load_json("design_gate.json")["conventions"]["flux_grid"]["h_values"]:
        assert cm.tadpoles(cm.cfi_fluxes(h))["zero"]
    fl = cm.cfi_fluxes(8)
    w = cm.structure_constants(fl["a"], fl["b"])
    assert cm.jacobi_full(w)[0] == 0
    for name, closed in (("a", False), ("h1", False), ("h2", False), ("b", True), ("c", True), ("o", True)):
        assert cm.stack_checks(w, fl, cm.STACKS[name][1])["closed"] is closed


def test_mu1_over_R6():
    t = sp.Symbol("t", positive=True)
    tau = 2 * sp.sqrt(3)
    w = cm.structure_constants([16] * 3, cm.cfi_fluxes(8)["b"])
    g = geometry.vacuum_metric(t, tau)
    R = sp.simplify(geometry.milnor_R(w, g))
    L = geometry.laplacian_block(16, 4, g, 1, 0)
    mu = list(L.eigenvals())[0]
    assert sp.simplify(mu / R) == sp.Rational(3, 10)


# ---------------------------------------------------------- verdict logic

def measured():
    r = load("results.json")
    return r, r["checks"]


def test_grades_recomputed_from_record():
    r, C = measured()
    ev = vd.evaluate(C)
    assert ev["grades"] == r["grades"]
    assert ev["primary_verdict"] == r["primary_verdict"] == "AXION-UNLIFTED"
    assert ev["verdict_classes"] == r["verdict_classes"] == ["AXION-UNLIFTED", "CONTROL-FAIL", "CONSISTENCY-FAIL"]
    assert ev["recommendation"] == r["recommendation"] == "RECOMMEND-NOT-PRIMARY"
    assert r["grades"]["chirality"] == "FAIL"


def test_grade_flip_sequence():
    r, C = measured()
    g = dict(r["grades"])
    assert vd.verdict_from_grades(g)["primary_verdict"] == "AXION-UNLIFTED"
    g["closed"] = "PASS"
    assert vd.verdict_from_grades(g)["primary_verdict"] == "CONTROL-FAIL"
    g["control"] = "PASS"
    assert vd.verdict_from_grades(g)["primary_verdict"] == "CONSISTENCY-FAIL"
    g["d6"] = "PASS"
    assert vd.verdict_from_grades(g)["primary_verdict"] == "C1-CANDIDATE"


@pytest.mark.parametrize("key,new", [("closed", "PASS"), ("control", "PASS"), ("d6", "PASS")])
def test_single_grade_flip_changes_verdict(key, new):
    r, C = measured()
    g = dict(r["grades"])
    base = vd.verdict_from_grades(g)
    g[key] = new
    assert vd.verdict_from_grades(g) != base


def test_record_mutation_flips_grade():
    r, C = measured()
    C2 = copy.deepcopy(C)
    C2["G15"]["count"] = 0
    C2["G17"]["status"] = "PASS"
    assert vd.closed_grade(C2) == "PASS"
    C3 = copy.deepcopy(C)
    C3["G18"]["status"] = "PASS"
    assert vd.control_grade(C3) == "PASS"
    assert vd.evaluate(C3)["recommendation"] == "HOLD"
    C4 = copy.deepcopy(C)
    C4["G11"]["status"] = "PASS"
    assert vd.d6_grade(C4) == "PASS"


def test_reachability():
    base = {"closed": "PASS", "control": "PASS", "d6": "PASS", "chirality": "OPEN"}
    assert vd.verdict_from_grades(base)["primary_verdict"] == "C1-CANDIDATE"
    for key, val, cls in (("closed", "FAIL-AXION", "AXION-UNLIFTED"), ("control", "FAIL", "CONTROL-FAIL"),
                          ("d6", "FAIL", "CONSISTENCY-FAIL"), ("control", "OPEN", "INCOMPLETE")):
        g = dict(base)
        g[key] = val
        assert vd.verdict_from_grades(g)["primary_verdict"] == cls
    assert vd.kk_m2L2(10, 2) == 120 and vd.g18_status(None, 120) == "PASS"
    assert vd.g18_status(4, None) == "FAIL" and vd.g18_status(None, None) == "OPEN"
    assert vd.g19_status([(0.2, 0.05)]) == "PASS" and vd.g19_status([(1.5, 0.05)]) == "FAIL"
    r, C = measured()
    assert C["G11"]["per_stack"]["b"]["closed"] and C["G11"]["per_stack"]["b"]["vz_offshell_ok"]


def test_controls():
    r, C = measured()
    ctr = r["controls"]
    assert all(v["pass"] for v in ctr.values())
    assert ctr["P1"]["closed_grade"] == "PASS" and ctr["P1"]["n_massless"] == 0
    assert ctr["N1"]["verdict"] == "CONSISTENCY-FAIL" and ctr["N1"]["required_fail_status"] == "FAIL"
    assert ctr["N2"]["verdict"] == "CONSISTENCY-FAIL" and ctr["N2"]["required_fail_status"] == "FAIL"
    assert ctr["N3"]["verdict"] == "AXION-UNLIFTED" and ctr["N3"]["n_exact_shift_symmetries"] == 3


def test_key_input_mutation_detected():
    """Changing b12 from 4 to 8 (or q from h-2 to h-4) must flip the consistency checks."""
    import checks
    assert checks.g01(cm.cfi_fluxes(8))["status"] == "PASS"
    assert checks.g01(cm.cfi_fluxes(8, b12_override=8))["status"] == "FAIL"
    assert cm.tadpoles(cm.cfi_fluxes(8))["zero"]
    assert not cm.tadpoles(cm.cfi_fluxes(8, q_shift=-4))["zero"]


# ------------------------------------------------------- handoff per field

def current_branch():
    return subprocess.run(["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=HERE, capture_output=True, text=True).stdout.strip()


def numeq(x, y, tol):
    try:
        return abs(mp.mpf(x) - mp.mpf(y)) < tol
    except (TypeError, ValueError):
        return False


def report_tally():
    with open(common.path("report.md"), encoding="utf-8") as f:
        text = f.read()
    m = re.search(r"\*\*Severity tally\.\*\* CRITICAL (\d+), MAJOR (\d+), MINOR (\d+), VERIFIED_PASS (\d+), OPEN (\d+)\.", text)
    return dict(zip(("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"), [int(x) for x in m.groups()]))


@pytest.fixture(scope="module")
def ref():
    r, C = measured()
    ev = vd.evaluate(C)
    grid = common.load_json("design_gate.json")["conventions"]["flux_grid"]["h_values"]
    first = min(h for h in grid if gs_indep(h) <= 0.3 and curv_indep(h) <= 0.1)
    fl = cm.cfi_fluxes(8)
    w = cm.structure_constants(fl["a"], fl["b"])
    failing = sorted(n for n in list(cm.STACKS) + [k + "'" for k in cm.STACKS]
                     if not (lambda sc: sc["closed"] and sc["vz_offshell_ok"])(
                         cm.stack_checks(w, fl, cm.mirror(cm.STACKS[n[:-1]][1]) if n.endswith("'") else cm.STACKS[n][1])))
    K = cm.killing_form(w)
    tally = {k: 0 for k in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")}
    for f_ in r["findings"]:
        tally[f_["severity"]] += 1
    kk_val, _ = kk_indep(8)
    return {"r": r, "ev": ev, "first": first, "failing": failing, "lam": lam_indep(8)[0], "kk": kk_val,
            "gs": gs_indep(8), "z0": z0_indep(), "shift": shift_symmetry_exact(),
            "neg_def": all(K[i][i] < 0 for i in range(6)) and all(K[i][j] == 0 for i in range(6) for j in range(6) if i != j),
            "tally": tally, "report_tally": report_tally(), "fermion_min": min(fermion_spectrum(8, 30))}


def field_checks(H, R):
    ev, r = R["ev"], R["r"]
    c = {
        "track": lambda: H["track"] == "24L",
        "branch": lambda: H["branch"] == BRANCH == current_branch(),
        "primary_verdict": lambda: H["primary_verdict"] == ev["primary_verdict"],
        "verdict_classes": lambda: H["verdict_classes"] == ev["verdict_classes"],
        "recommendation": lambda: H["recommendation"] == ev["recommendation"],
        "c1_witness": lambda: H["c1_witness"] is (ev["primary_verdict"] == "C1-CANDIDATE"),
        "axion_massless_leading_order": lambda: H["axion_massless_leading_order"] is R["shift"],
        "axion_direction_ImS_ImU": lambda: H["axion_direction_ImS_ImU"] == R["z0"],
        "n_massless_physical": lambda: H["n_massless_physical"] == (1 if R["shift"] else 0) == r["checks"]["G15"]["count"],
        "lam_primary": lambda: numeq(H["lam_primary"], R["lam"], mp.mpf(10) ** -25),
        "m2L2_primary_min": lambda: numeq(H["m2L2_primary_min"], R["fermion_min"], mp.mpf(10) ** -12),
        "mKK2L2_primary": lambda: numeq(H["mKK2L2_primary"], R["kk"], mp.mpf(10) ** -15),
        "mKK2L2_supremum": lambda: H["mKK2L2_supremum"] == 4,
        "mu1sq_over_R6": lambda: H["mu1sq_over_R6"] == "3/10",
        "VR_over_V0_formula": lambda: H["VR_over_V0_formula"] == "(100/3) lam/(16 lam + lam0 - 1)",
        "g_s_primary": lambda: numeq(H["g_s_primary"], R["gs"], mp.mpf(10) ** -12),
        "first_control_h": lambda: H["first_control_h"] == R["first"],
        "failing_stacks_G11": lambda: H["failing_stacks_G11"] == R["failing"],
        "algebra": lambda: H["algebra"] == ("so(4) = su(2)+su(2)" if R["neg_def"] else "not compact semisimple"),
        "chirality_max_abs_intersection_cover": lambda: H["chirality_max_abs_intersection_cover"] == 1
                                                         == r["checks"]["G20"]["cover_scan"]["max_abs_intersection"],
        "controls_all_pass": lambda: H["controls_all_pass"] is all(v["pass"] for v in r["controls"].values()),
        "next_computation_cost": lambda: H["next_computation_cost"] == r["next_computation"]["cost"] == "<= 1 CPU core-hour, $0 remote",
        "C2_C5_M02": lambda: H["C2_C5_M02"] == "OPEN",
        "uplift": lambda: H["uplift"] == "OPEN",
        "remote_usd": lambda: H["remote_usd"] == 0,
        "push_or_pr": lambda: H["push_or_pr"] is False,
    }
    for k in ("closed", "control", "d6", "chirality"):
        c["grades." + k] = (lambda k=k: H["grades"][k] == ev["grades"][k])
    for k in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"):
        c["severity_tally." + k] = (lambda k=k: H["severity_tally"][k] == R["tally"][k] == R["report_tally"][k])
    return c


def leaves(d, prefix=""):
    out = []
    for k, v in d.items():
        p = prefix + k
        if isinstance(v, dict):
            out += leaves(v, p + ".")
        else:
            out.append(p)
    return out


def get_set(d, path, value=None):
    keys = path.split(".")
    for k in keys[:-1]:
        d = d[k]
    if value is not None:
        d[keys[-1]] = value
    return d[keys[-1]]


def mutate(v):
    if isinstance(v, bool):
        return not v
    if isinstance(v, int):
        return v + 1
    if isinstance(v, float):
        return v + 0.5
    if isinstance(v, list):
        v = list(v)
        v[0] = mutate(v[0])
        return v
    if isinstance(v, str):
        try:
            x = mp.mpf(v)
            return mp.nstr(x * mp.mpf("1.001") + mp.mpf("0.001"), 30)
        except (TypeError, ValueError):
            return v + "X"
    raise TypeError(type(v))


def test_handoff_all_fields_consistent(ref):
    H = load("wave24_handoff.json")
    checks_ = field_checks(H, ref)
    assert set(checks_) == set(leaves(H)), set(leaves(H)) ^ set(checks_)
    bad = [k for k, fn in checks_.items() if not fn()]
    assert not bad, bad


def test_handoff_every_field_mutation_detected(ref):
    H0 = load("wave24_handoff.json")
    escaped = []
    for path in leaves(H0):
        H = copy.deepcopy(H0)
        get_set(H, path, mutate(get_set(H, path)))
        if all(fn() for fn in field_checks(H, ref).values()):
            escaped.append(path)
    assert not escaped, escaped


def test_handoff_matches_results():
    H = load("wave24_handoff.json")
    r = load("results.json")
    assert H["primary_verdict"] == r["primary_verdict"] and H["grades"] == r["grades"]
    assert H["lam_primary"] == r["headline"]["lam_primary"]
    assert H["mKK2L2_primary"] == r["headline"]["mKK2L2_primary"]
    assert H["severity_tally"] == r["severity_tally"]


# ---------------------------------------------------------------- Lean

def test_lean_live():
    import lean_check
    st = lean_check.status()
    assert st["exit_code"] == 0 and st["errors"] == 0 and st["warnings"] == 0
    assert st["sorry"] == 0 and st["native_decide"] == 0 and st["axioms_ok"]
    assert st["live_mutations"] == len(st["mutations"]) >= 3
    rec = load("lean_status.json")
    assert rec["theorems"] == st["theorems"] and rec["live_mutations"] == st["live_mutations"]
