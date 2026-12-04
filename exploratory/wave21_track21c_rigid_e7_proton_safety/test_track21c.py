"""Track 21C test suite: hygiene, headline numbers, live recomputation, mutations, Lean, handoff.

Run from this folder:  python3 -B -m pytest -p no:cacheprovider -W error -v test_track21c.py
"""
from __future__ import annotations

import json
import math
import os
import re
import shutil
import subprocess
from fractions import Fraction as Fr

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
PDFFONTS = "/opt/homebrew/bin/pdffonts"
LEAN_FILE = os.path.join(HERE, "lean", "Track21C.lean")
BANNED = bytes([111, 114, 120])
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


@pytest.fixture(scope="session", autouse=True)
def _teardown_bytecode():
    yield
    for root, dirs, files in os.walk(HERE):
        for fn in files:
            if fn.endswith(".pyc"):
                os.remove(os.path.join(root, fn))
        for d in list(dirs):
            if d == "__pycache__":
                p = os.path.join(root, d)
                for fn in os.listdir(p):
                    os.remove(os.path.join(p, fn))
                os.rmdir(p)


def load(name):
    with open(os.path.join(HERE, name)) as f:
        return json.load(f, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))


def read_text(name):
    with open(os.path.join(HERE, name), encoding="utf-8") as f:
        return f.read()


def all_files():
    out = []
    for root, dirs, files in os.walk(HERE):
        dirs[:] = [d for d in dirs if d != "__pycache__"]
        for fn in files:
            if not fn.endswith(".pyc"):
                out.append(os.path.join(root, fn))
    return out


def lean_run(src, extra=""):
    env = dict(os.environ, ELAN_OFFLINE="1")
    p = subprocess.run([LEAN, "--stdin"], input=(src + extra).encode(), capture_output=True, env=env,
                       cwd=os.path.join(HERE, "lean"))
    return p.returncode, p.stdout.decode() + p.stderr.decode()


# ---------------------------------------------------------------- hygiene

def test_no_banned_token_anywhere():
    bad = []
    for p in all_files():
        with open(p, "rb") as f:
            if BANNED in f.read().lower():
                bad.append(os.path.relpath(p, HERE))
        if BANNED in os.path.relpath(p, HERE).lower().encode():
            bad.append("name:" + p)
    assert not bad, bad


def test_json_strict_rfc8259():
    names = [os.path.relpath(p, HERE) for p in all_files() if p.endswith(".json")]
    assert {"tier_a.json", "tier_b.json", "task4.json", "xcheck.json", "handoff_21c.json"} <= set(names)
    for n in names:
        load(n)


def test_decisions_tsv_append_only_and_unique():
    text = read_text("decisions.tsv")
    rows = text.splitlines()
    assert len(rows) == len(set(rows))
    ids = [r.split("\t")[0] for r in rows]
    assert len(ids) == len(set(ids))
    assert all(len(r.split("\t")) == 6 for r in rows)
    frozen = subprocess.run(["git", "show", "92fa997:exploratory/wave21_track21c_rigid_e7_proton_safety/decisions.tsv"],
                            capture_output=True, cwd=HERE, check=True).stdout.decode().splitlines()
    assert all(r in rows for r in frozen), "a frozen row was edited"
    frozen_ids = {r.split("\t")[0] for r in frozen}
    assert all(i.startswith("AMD") for i in ids if i not in frozen_ids)


def test_report_bytes_labels_and_closing_section():
    with open(os.path.join(HERE, "report.md"), "rb") as f:
        raw = f.read()
    bad = [b for b in raw if (b < 0x20 and b not in (0x09, 0x0A)) or b == 0x7F]
    assert not bad
    text = raw.decode("utf-8")
    for lab in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"):
        assert lab in text
    heads = re.findall(r"^#+ (.+)$", text, flags=re.M)
    assert heads[-1].strip() == "Honest Open Limits"
    for key in ("Tier A", "Tier B", "Observable map", "CERTIFIED", "NUMERICAL", "CITED", "Task 1", "Task 2",
                "Task 3", "Task 4", "Task 5"):
        assert key in text
    assert "strict pass" not in text.lower().replace("never a strict pass", "").replace("not a strict pass", "")


def _png_dpi(path):
    with open(path, "rb") as f:
        data = f.read()
    assert data[:8] == b"\x89PNG\r\n\x1a\n"
    i = 8
    while i < len(data):
        n = int.from_bytes(data[i:i + 4], "big")
        typ = data[i + 4:i + 8]
        if typ == b"pHYs":
            x = int.from_bytes(data[i + 8:i + 12], "big")
            return x * 0.0254
        i += 12 + n
    return None


def test_figures_arial_300dpi_no_date():
    figs = sorted(p for p in os.listdir(os.path.join(HERE, "figures")))
    stems = {os.path.splitext(p)[0] for p in figs}
    assert stems == {"fig_lifetime_bands", "fig_instanton_actions", "fig_bu_running"}
    assert os.path.exists(PDFFONTS)
    for s in stems:
        png = os.path.join(HERE, "figures", s + ".png")
        pdf = os.path.join(HERE, "figures", s + ".pdf")
        assert abs(_png_dpi(png) - 300) < 0.5
        out = subprocess.run([PDFFONTS, pdf], capture_output=True, check=True).stdout.decode().splitlines()[2:]
        fonts = {ln.split()[0].split("+")[-1] for ln in out if ln.strip()}
        assert fonts == {"ArialMT"}, fonts
        with open(pdf, "rb") as f:
            assert b"CreationDate" not in f.read()


# ---------------------------------------------------------------- headline numbers (tier A)

def test_tier_a_headlines():
    a = load("tier_a.json")
    assert a["verdict"]["tier_A"] == "PASS"
    assert a["P0"]["order"] == 6 and a["P0"]["tier_a_pass"] is False and str(a["P0"]["N_D3"]) == "13"
    assert a["B45"]["order"] == 4 and a["B45"]["tier_a_pass"] is True and str(a["B45"]["N_D3"]) == "0"
    assert a["C45"]["order"] == 4 and a["C45"]["tier_a_pass"] is True
    assert a["P0"]["classes"]["QLd"] == a["P0"]["mu_class"]
    assert a["scans"]["box8_frozen"]["n_pass"] == 2 and a["scans"]["box10_frozen_stability"]["n_pass"] == 6


def test_lattice_live_and_order_two_rpv():
    import flux as fx
    import lattice as lt
    import tier_a as ta
    for spec in (ta.B45, ta.C45):
        g = lt.lattice_generators(fx.flux_matrix(**{k: spec[k] for k in ("n", "phi5", "phi6")}))
        lat = lt.ChargeLattice(g)
        a = {k: lt.dynkin456(v) for k, v in lt.operators(spec["copy"]).items()}
        for op in ("QLd", "LLe", "udd", "LHu"):
            assert not lat.contains(a[op])
            assert lat.contains(tuple(2 * x for x in a[op]))
        for op in ("mu_HuHd", "QQQL", "uude", "Y_QuHu", "Y_QdHd", "Y_LeHd"):
            assert lat.contains(a[op])


# ---------------------------------------------------------------- headline numbers (tier B)

def test_tier_b_verdicts_follow_frozen_rules():
    import proton as pr
    import tierb
    b = load("tier_b.json")
    assert b["tier_B_overall"] == "UNDECIDED" and b["observable_map_overall"] == "NOT-READY"
    assert abs(b["alpha_local"] - 0.0027 / 30) < 1e-18
    for name, c in b["cosets"].items():
        lo, hi = c["band"]["tau_lo"], c["band"]["tau_hi"]
        assert lo == {"epi": 0.0, "nuk": 0.0}
        assert c["dim5"]["status"] == "NOT-COMPUTED"
        assert tierb.decide(lo, hi) == c["tier_B"] == "UNDECIDED"
        assert hi["epi"] > pr.SK_EPI and hi["nuk"] > pr.SK_NUK
        om, _ = tierb.observable_map(lo, hi)
        assert om == c["observable_map"] == "NOT-READY"
        assert hi["epi"] == max(c["dim6_TD"]["band"]["tau_epi"][1], b["dim6_BU"]["band"]["tau_epi"][1])


def test_tier_b_headline_numbers():
    b = load("tier_b.json")
    p0, b45 = b["cosets"]["P0"], b["cosets"]["B45"]
    assert abs(p0["actions"]["QLd"]["S_LB_min"] - 22.9097) < 1e-3
    assert abs(p0["dim4"]["S_LB_needed_for_SK_safety"] - 35.7560) < 1e-3
    assert p0["actions"]["QLd"]["S_LB_min"] < p0["dim4"]["S_LB_needed_for_SK_safety"] < p0["actions"]["QLd"]["S_UB_min"]
    assert p0["dim4"]["tau4_min_epi"] < 2.4e34
    assert b45["dim4"]["status"].startswith("EXACTLY FORBIDDEN")
    assert b45["actions"]["mu_HuHd"]["S_UB_min"] > 300 > 40 > b45["actions"]["mu_HuHd"]["S_LB_min"]
    assert p0["mu"]["status"].startswith("PERTURBATIVE WITH SPURIONS")
    assert p0["region"]["M002_verdict"] == b45["region"]["M002_verdict"] == "CONTROL-FAIL"
    lo, hi = b["dim6_BU"]["band"]["tau_epi"]
    assert 1e31 < lo < 1e32 < 1e38 < hi < 1e39
    assert 2e38 < p0["dim6_TD"]["band"]["tau_epi"][0] < 3e38
    assert abs(b["kill_reach"]["HK_epi"] / 1.92795e34 - 1) < 1e-4
    assert p0["MKK_over_MGUT_BU"][0] > 10


def test_live_rate_and_instanton_recompute():
    import instantons as ins
    import moduli as md
    import proton as pr
    import flux as fx
    b = load("tier_b.json")
    r = b["dim6_BU"]["central_alpha_s"][0]
    import running as rn
    s1, s2 = rn.a_s_factors(r["msusy"], r["M_GUT"])
    t = pr.tau_epi(r["M_GUT"], r["alpha_inv"], s1, s2, pr.w_pi0(), pr.A_L)
    assert abs(t / r["tau_epi"] - 1) < 1e-9
    row0 = b["cosets"]["P0"]["instanton_rows"][0]
    assert row0["rho"] == "0"
    o = row0["ops"]["QLd"]
    g = ins.generators(fx.P0)
    q = (1, -2 - 2, 0 + 2)                      # QLd x S2^2: (1,-2,0) + 2 (0,-1,1)
    assert o["lb_monomial"] == [0, 2]
    lb, _, st = ins.lp_lower_bound(g, tuple(o["lb_sign"] * x for x in q), md.t_point(md.U_HAT["P0"], Fr(0)))
    assert st == "ok" and str(lb) == o["lb_tau_raw"]


def test_lb_never_exceeds_ub():
    b = load("tier_b.json")
    for c in b["cosets"].values():
        for r in c["instanton_rows"]:
            for o in r["ops"].values():
                if o["lb_tau_raw"] is not None and o["ub_tau_raw"] is not None:
                    assert Fr(o["lb_tau_raw"]) <= Fr(o["ub_tau_raw"])
            if "neutral_meeting_sigma" in r:
                n = r["neutral_meeting_sigma"]
                assert Fr(n["lb_tau_raw"]) <= Fr(n["ub_tau_raw"])


def test_crosschecks_and_task4():
    x = load("xcheck.json")
    assert x["pass"] is True and x["rates_max_rel_diff"] < 1e-9 and x["ring_mismatches"] == 0
    t4 = load("task4.json")
    assert t4["massless_hypercharge"]["C_rem_dot_images"] == [0, 0, 0, 0, 0]
    assert t4["P0_table1_reproduced"] is True
    assert t4["lsp"]["B45"]["acts_as_matter_parity_on_checked_MSSM_operators"] is True
    assert t4["lsp"]["P0"]["acts_as_matter_parity_on_checked_MSSM_operators"] is False
    assert all(not v["complete_su5_multiplets"] for v in t4["spectrum"].values())
    import instantons as ins
    assert ins.dp6_check()


# ---------------------------------------------------------------- mutations (Python)

def test_mutation_decision_rule_is_live():
    import tierb
    hi = {"epi": 1e40, "nuk": 1e40}
    assert tierb.decide({"epi": 3e34, "nuk": 6e33}, hi) == "PASS"
    assert tierb.decide({"epi": 0.0, "nuk": 0.0}, {"epi": 2.3e34, "nuk": 1e40}) == "FAIL"
    assert tierb.observable_map({"epi": 0.0, "nuk": 0.0}, {"epi": 1.0e34, "nuk": 1e40})[0] == "READY-CONDITIONAL"


def test_mutation_rate_crosscheck_detects_change():
    import proton as pr
    import xcheck
    args = (1e16, 25.0, 2.2, 2.3, pr.w_pi0(), pr.A_L)
    good = float(xcheck.tau_epi_mp(*args))
    assert abs(good / pr.tau_epi(*args) - 1) < 1e-12
    bad = float(xcheck.tau_epi_mp(1e16, 25.0, 2.2, 2.3, pr.w_pi0() * 1.001, pr.A_L))
    assert abs(bad / pr.tau_epi(*args) - 1) > 1e-9


def test_mutation_lattice_membership_detects_change():
    import flux as fx
    import lattice as lt
    import tier_a as ta
    g = lt.lattice_generators(fx.flux_matrix(**{k: ta.B45[k] for k in ("n", "phi5", "phi6")}))
    mu = lt.dynkin456(lt.operators("B")["mu_HuHd"])
    assert lt.ChargeLattice(g).contains(mu)
    assert not lt.ChargeLattice([[2 * x for x in v] for v in g]).contains(mu)


# ---------------------------------------------------------------- Lean

def test_lean_compiles_clean_no_sorry():
    src = read_text("lean/Track21C.lean")
    code, out = lean_run(src)
    assert code == 0 and out.strip() == "", out
    no_comments = re.sub(r"/-.*?-/", "", src, flags=re.S)
    no_comments = re.sub(r"--.*", "", no_comments)
    assert "sorry" not in no_comments and "native_decide" not in no_comments and "axiom " not in no_comments
    assert "import Mathlib" not in no_comments


def test_lean_axioms():
    src = read_text("lean/Track21C.lean")
    names = re.findall(r"^theorem (\w+)", src, flags=re.M)
    assert len(names) == 40
    extra = "\n" + "\n".join("#print axioms Track21C.%s" % n for n in names) + "\n"
    code, out = lean_run(src, extra)
    assert code == 0, out
    used = set()
    for m in re.finditer(r"depends on axioms: \[([^\]]*)\]", out):
        used |= {s.strip() for s in m.group(1).split(",")}
    assert used <= ALLOWED_AXIOMS, used
    assert out.count("'Track21C.") == len(names)


LEAN_MUTATIONS = [
    ("theorem b45_mu_in_L : comb Bg0 Bg1 Bg2 Bg3 Bg4 1 4 9 11 0", "theorem b45_mu_in_L : comb Bg0 Bg1 Bg2 Bg3 Bg4 1 4 9 12 0"),
    ("def crem : List Int := [0,0,0,1,-1,0,0]", "def crem : List Int := [0,0,1,-1,0,0,0]"),
    ("c0 c1 c2 c3 c4 ≠ ⟨1, -2, 0⟩", "c0 c1 c2 c3 c4 ≠ ⟨1, -3, 0⟩"),
    ("tad4 b45n2 b45p5 b45f6 = -360", "tad4 b45n2 b45p5 b45f6 = -352"),
]


@pytest.mark.parametrize("old,new", LEAN_MUTATIONS)
def test_lean_mutation_breaks(old, new):
    src = read_text("lean/Track21C.lean")
    assert src.count(old) == 1, old
    code, out = lean_run(src.replace(old, new))
    assert code != 0 and "error" in out


# ---------------------------------------------------------------- handoff consistency

def test_handoff_fields_match_sources():
    h = load("handoff_21c.json")
    a, b, t4, x = load("tier_a.json"), load("tier_b.json"), load("task4.json"), load("xcheck.json")
    p0, b45 = b["cosets"]["P0"], b["cosets"]["B45"]
    hn = h["headline_numbers"]
    assert h["tier_A"]["verdict"] == a["verdict"]["tier_A"] == "PASS"
    assert h["tier_A"]["P0_group_order"] == a["P0"]["order"]
    assert h["tier_A"]["witness_group_order"] == a["B45"]["order"]
    assert h["tier_A"]["witness_N_D3"] == a["B45"]["N_D3"]
    assert h["tier_A"]["conditions"] == a["verdict"]["conditions"]
    assert h["tier_B"]["verdict"] == b["tier_B_overall"]
    assert h["tier_B"]["per_coset"] == {k: v["tier_B"] for k, v in b["cosets"].items()}
    assert h["tier_B"]["recommendation"] == "HOLD" and h["tier_A"]["recommendation"].startswith("PASS")
    assert h["observable_map"]["verdict"] == b["observable_map_overall"] and h["observable_map"]["prediction_json_frozen"] is False
    pairs = {
        "tau_hi_epi_P0": p0["band"]["tau_hi"]["epi"], "tau_hi_nuk_P0": p0["band"]["tau_hi"]["nuk"],
        "tau_hi_epi_B45": b45["band"]["tau_hi"]["epi"], "tau_lo": 0.0,
        "BU_dim6_epi_band": b["dim6_BU"]["band"]["tau_epi"], "TD_dim6_epi_band_P0": p0["dim6_TD"]["band"]["tau_epi"],
        "kill_reach_HK_epi": b["kill_reach"]["HK_epi"], "kill_reach_HK_nuk": b["kill_reach"]["HK_nuk"],
        "kill_reach_DUNE_nuk": b["kill_reach"]["DUNE_nuk"], "alpha_local": b["alpha_local"],
        "P0_S_LB_min_QLd": p0["actions"]["QLd"]["S_LB_min"], "P0_S_UB_min_QLd": p0["actions"]["QLd"]["S_UB_min"],
        "P0_S_needed_dim4": p0["dim4"]["S_LB_needed_for_SK_safety"],
        "B45_S_LB_min_mu": b45["actions"]["mu_HuHd"]["S_LB_min"], "B45_S_UB_min_mu": b45["actions"]["mu_HuHd"]["S_UB_min"],
        "M_KK_range_P0": p0["region"]["M_KK_range"], "MKK_over_MGUT_P0": p0["MKK_over_MGUT_BU"],
        "BU_alpha_inv_outside_23_26_msusy_GeV": b["dim6_BU"]["alpha_inv_outside_band_msusy"],
        "BU_central_epi_below_SK_msusy_GeV": b["dim6_BU"]["central_below_SK_epi_msusy"],
        "vectorlike_pairs": {k: v["total_vectorlike_pairs"] for k, v in t4["spectrum"].items()},
        "vectorlike_delta_b1_minus_b2": {k: v["delta_b1_minus_b2"] for k, v in t4["spectrum"].items()},
        "xcheck_rates_max_rel": x["rates_max_rel_diff"], "xcheck_pass": x["pass"],
    }
    assert set(pairs) == set(hn)
    for k, v in pairs.items():
        assert hn[k] == v, k
    assert h["lsp"] == {k: v["acts_as_matter_parity_on_checked_MSSM_operators"] for k, v in t4["lsp"].items()}
    assert h["flagged_not_run"] == t4["flagged_not_run"]


def test_report_numbers_match_json():
    text = read_text("report.md")
    b = load("tier_b.json")
    p0 = b["cosets"]["P0"]
    for v in ("%.2f" % p0["actions"]["QLd"]["S_LB_min"], "%.2f" % p0["dim4"]["S_LB_needed_for_SK_safety"],
              "%.2f" % p0["actions"]["QLd"]["S_UB_min"], "%.1e" % b["kill_reach"]["HK_epi"]):
        assert v in text, v
    assert "%.1e" % b["dim6_BU"]["band"]["tau_epi"][0] in text
    assert "%.1e" % p0["band"]["tau_hi"]["epi"] in text


def test_no_files_outside_folder_or_paper_dirs_touched():
    out = subprocess.run(["git", "status", "--porcelain", "--", "../../paper1", "../../paper2", "../../paper3_su3_kms",
                          "../../paper4_4d_graviton_bootstrap"], capture_output=True, cwd=HERE, check=True).stdout
    assert out == b""
    assert shutil.which("git")
    assert math.isfinite(1.0)
