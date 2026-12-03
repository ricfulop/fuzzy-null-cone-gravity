"""Audit X19F test suite.

Run from this folder:
  uv run --isolated --no-project --with camb==2.0.5 --with numpy==2.3.4 --with scipy==1.16.2 --with pytest==8.4.2 \
      python -m pytest -p no:cacheprovider -W error -v
"""
import copy
import csv
import importlib.util
import json
import os
import re
import struct
import subprocess
import sys
import tarfile
from io import BytesIO
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT))
import addendum_spec as asp  # noqa: E402
import audits  # noqa: E402
import bao_core as bc  # noqa: E402
import handoff  # noqa: E402
import manifest  # noqa: E402
import power as pw  # noqa: E402

LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
PDFFONTS = "/opt/homebrew/bin/pdffonts"
BANNED = chr(111) + chr(114) + chr(120)
X19F_CENTER = 21.99839503170221
X19F_SIGMA = 0.1152004533
TEXT_SUFFIXES = (".py", ".md", ".json", ".tsv", ".txt", ".lean", ".covmat", ".paramnames")


def load(name):
    with (ROOT / name).open() as handle:
        return json.load(handle)


def files():
    return [p for p in sorted(ROOT.rglob("*")) if p.is_file() and "__pycache__" not in p.parts]


@pytest.fixture(scope="session", autouse=True)
def remove_bytecode():
    yield
    for p in ROOT.rglob("*.pyc"):
        p.unlink()
    for d in sorted(ROOT.rglob("__pycache__"), reverse=True):
        if d.is_dir() and not any(d.iterdir()):
            d.rmdir()


@pytest.fixture(scope="session")
def inp():
    return pw.load_inputs()


# ----------------------------------------------------------------------------- hygiene
def test_strict_json():
    def bad(token):
        raise ValueError(token)
    for p in files():
        if p.suffix == ".json":
            with p.open() as handle:
                json.loads(handle.read(), parse_constant=bad)


def test_banned_token_and_control_characters():
    for p in files():
        assert BANNED not in p.name.lower(), p
        data = p.read_bytes()
        assert BANNED.encode() not in data.lower(), p
        if p.suffix in TEXT_SUFFIXES:
            text = data.decode("utf-8")
            assert not re.search(r"[\x00-\x08\x0b\x0c\x0e-\x1f\x7f]", text), p


def png_dpi(path):
    data = path.read_bytes()
    k = data.index(b"pHYs")
    ppx, ppy, unit = struct.unpack(">IIB", data[k + 4:k + 13])
    assert unit == 1
    return ppx * 0.0254, ppy * 0.0254


def test_figures_arial_and_dpi():
    pdfs = sorted((ROOT / "figures").glob("*.pdf"))
    assert len(pdfs) == 3
    for pdf in pdfs:
        out = subprocess.run([PDFFONTS, str(pdf)], capture_output=True, text=True, check=True).stdout
        fonts = {ln.split()[0].split("+")[-1] for ln in out.splitlines()[2:] if ln.strip()}
        assert fonts and fonts <= {"ArialMT", "Arial-BoldMT"}, (pdf, fonts)
        png = pdf.with_suffix(".png")
        dx, dy = png_dpi(png)
        assert abs(dx - 300) < 1 and abs(dy - 300) < 1
    with (ROOT / "figures.py").open() as handle:
        src = handle.read()
    assert "$" not in src


def test_decisions_tsv():
    with (ROOT / "decisions.tsv").open() as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    assert rows[0] == ["id", "decision", "rationale", "alternatives_considered", "impact"]
    body = [tuple(r) for r in rows[1:]]
    assert len(body) == len(set(body)) >= 20
    assert len({r[0] for r in body}) == len(body)
    assert all(len(r) == 5 for r in body)


def test_report_structure():
    with (ROOT / "report.md").open() as handle:
        text = handle.read()
    for tag in ("(a) Blinding", "(b) Prediction", "(c) Power", "(d) Inventory", "(e) Echo", "(f)"):
        assert tag in text, tag
    for v in ("CLEAN", "CONFIRMED", "NEAR-POWERLESS", "NONE-READY CONFIRMED", "VALID"):
        assert v in text
    for label in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"):
        assert label in text
    assert "Certified" in text and "Numerical" in text
    heads = re.findall(r"^## (.+)$", text, re.M)
    assert heads[-1].strip() == "Honest Open Limits"
    assert "not a detection" in text and "A_L" in text


def test_manifest_matches_inputs():
    assert load("input_manifest.json") == manifest.build()
    assert load("input_manifest.json")["dr3_or_later_bao_data_downloaded"] is False


# ----------------------------------------------------------------------------- prediction
def test_camb_center_and_sigma():
    import camb
    assert camb.__version__ == "2.0.5"
    import camb_path
    z, _, kind, _ = bc.load_dr2()
    i = bc.target_index(z, kind)
    v = camb_path.vector(camb_path.results(dict(bc.PLANCK_TABLE2_MEANS)), z, kind)
    stored = load("prediction_camb.json")["lcdm_planck"]
    assert abs(v[i] - stored["vector"][i]) < 1e-9
    assert abs(v[i] - X19F_CENTER) < 1e-6
    assert abs(stored["target_sigma_full_cov"] / X19F_SIGMA - 1) < 1e-4


def test_chain_path_recomputed():
    ch = bc.load_chain()
    mean, sd = bc.weighted_stats(bc.chain_dm_over_rd(ch) / ch["rdrag"], ch["weight"])
    pred = load("prediction_independent.json")["chain_path"]
    assert abs(mean - pred["DM_over_rd_mean"]) < 1e-9 and abs(sd - pred["DM_over_rd_sd"]) < 1e-9
    assert abs(sd / X19F_SIGMA - 1) < 1e-3
    assert abs(mean - X19F_CENTER) < 0.03 * X19F_SIGMA
    assert pred["n_rows"] == 25225 and pred["n_chains"] == 4


def test_decomposition_explains_17F_to_19F():
    d = load("prediction_independent.json")["decomposition_camb_gradient"]
    assert abs(d["sigma_17F_rounded_table_diagonal"] / 0.1069703362699396 - 1) < 2e-3
    assert abs(d["sigma_chain_marginal_diagonal"] - 0.1051120) < 5e-5
    assert d["step1_unrounding_change"] < 0 < d["step2_correlation_change"]
    assert abs(d["sigma_17F_rounded_table_diagonal"] + d["step1_unrounding_change"] + d["step2_correlation_change"]
               - d["sigma_full_covariance"]) < 1e-12
    terms = d["variance_terms"]
    assert abs(sum(terms.values()) - d["sigma_full_covariance"] ** 2) < 1e-12
    assert terms["omch2xtheta100"] > 0 and max(terms, key=terms.get) == "omch2"


def test_dr2_target_row_and_cpl_reference():
    z, y2, kind, c2 = bc.load_dr2()
    i = bc.target_index(z, kind)
    assert (z[i], kind[i]) == (0.934, "DM_over_rs") and abs(y2[i] - 21.576) < 1e-3
    pred = load("prediction_independent.json")
    assert abs(np.sqrt(c2[i, i]) - 0.161782) < 1e-6
    assert abs(pred["dr2"]["residual_sigma_likelihood"] + 2.12861) < 1e-4
    u3 = pred["cpl_c4"]["Union3"]["camb_DM_over_rd"]
    frozen = load("inputs/x19f_dr3_preregistration_32bc5ed.json")["references"]["Union3"]["DM_over_rd"]
    assert abs(u3 - frozen) < 1e-6 and abs(u3 - 21.663136) < 1e-6


# ----------------------------------------------------------------------------- power
def test_frozen_rule_reimplementation(inp):
    fp = pw.frozen_power(pw.load_inputs(use_19f_jacobian=True))
    frozen = load("inputs/x19f_dr3_preregistration_32bc5ed.json")
    for route in ("A", "B"):
        assert fp[route]["max_abs_edge_diff_vs_frozen"] < 1e-9
        table = frozen["routes"][route]["scenarios"]["rho_central"]["points"]
        for truth, key in (("LCDM", "truth_LCDM"), ("Union3", "truth_Union3")):
            ref = table[truth]["outcome_probabilities"]["headline"]
            for lab, p in fp[route][key]["outcomes"].items():
                assert abs(p - ref[lab]) < 1e-9, (route, truth, lab)


def test_power_headlines():
    pa = load("power_audit.json")
    fr = pa["frozen_rule_own_jacobian"]
    assert fr["A"]["power_reject_LCDM_given_Union3"] < 5e-4 and fr["B"]["power_reject_LCDM_given_Union3"] < 1e-6
    assert abs(fr["A"]["likelihood_ratio_of_NEITHER"] - 1) < 1e-3
    att = pa["attribution"]
    assert abs(att["sum_shapley"] - att["log10_ratio_all_off_vs_frozen"]) < 1e-9
    assert max(att["shapley_log10_power"], key=att["shapley_log10_power"].get) == "dr2_selection_guard"
    ad = pa["addendum"]
    assert abs(ad["slot_z"] - 3.0) < 1e-9
    p = ad["primary_multibin_reject_LCDM"]
    assert 0.015 < p["power_mc"] < 0.021 and p["size_mc"] < 1.35e-3
    assert ad["primary_multibin_reject_Union3"]["power_mc"] > 0.01
    assert ad["rho_true_low_0.60"]["size_mc"] < 1.35e-3 + 4 * np.sqrt(1.35e-3 / 2e5)
    assert 4.5 < ad["increment_volume_for_D_equal_3_with_sys"] < 5.5


def test_addendum_analytic_recomputed(inp):
    r = 5 / 3
    rho = 1 / np.sqrt(r)
    st = pw.directional(inp, pw.conditional(inp, "LCDM", rho, r), pw.conditional(inp, "Union3", rho, r), rho, r,
                        sys_frac=1e-3)
    ad = load("power_audit.json")["addendum"]["primary_multibin_no_envelope"]
    assert abs(st["D"] - ad["D_central"]) < 1e-10
    assert abs(st["D"] - 1.2712) < 1e-3


def test_addendum_proposal():
    spec = load("addendum_proposal.json")
    assert spec["status"].startswith("PROPOSAL ONLY") and "does not modify it" in spec["status"]
    c2 = np.array(spec["frozen_vectors"]["C2_DR2"])
    assert asp.evaluate(np.zeros(13), c2 * 1.01, spec)["label"] == "HOLD"
    sc = spec["self_check_synthetic"]
    assert sc["far_alternative_label"] == "LCDM_REJECTED" and sc["geometric_mean_max_abs_err_vs_C2_over_sqrt_r"] < 1e-12
    g = asp.geometric_mean(c2, c2 / 2.0)
    assert np.max(np.abs(g - c2 / np.sqrt(2.0))) < 1e-12
    pr = spec["pre_registered_power"]
    assert pr["reject_LCDM_given_Union3"]["power_mc"] == load("power_audit.json")["addendum"][
        "primary_multibin_reject_LCDM"]["power_mc"]


def test_mutation_of_dr2_target_breaks_reproduction():
    """Mutation test: shifting one DR2 input entry by 0.1 must break the frozen-edge reproduction."""
    mutated = pw.load_inputs(use_19f_jacobian=True)
    i = mutated["i"]
    y2 = mutated["y2"].copy()
    y2[i] += 0.1
    mutated["y2"] = y2
    ref = mutated["refs"]["LCDM"]
    gain = ref["Sigma"] @ np.linalg.inv(ref["Sigma"] + mutated["c2"])
    ref["post_mean"] = ref["mu"] + gain @ (y2 - ref["mu"])
    assert pw.frozen_power(mutated)["A"]["max_abs_edge_diff_vs_frozen"] > 1e-3


# ----------------------------------------------------------------------------- live audits
def test_blinding_audit_live():
    live = audits.blinding_audit()
    assert live == load("blinding_audit.json")
    assert live["tip_only_adds_files"] and all(live["freeze_files_byte_identical_at_tip"].values())
    assert all(live["rule_elements_present_in_freeze"].values())
    assert live["dr3_value_pattern_matches_in_19F_folder"] == []
    anc = live["ancestry"]
    assert anc["base_is_ancestor_of_freeze"] and anc["freeze_is_ancestor_of_tip"]
    assert not any(anc[f"{q}_in_19F_ancestry"] for q in audits.QUARANTINE)
    assert live["independent_release_check"]["desi_dr3_or_later_title_hits"] == []


def test_inventory_and_echo_audits_live():
    inv = audits.inventory_audit()
    assert inv == load("inventory_audit.json")
    assert inv["n_rows"] == 17 and inv["n_ready"] == 0 and inv["spot_checks_found"] == inv["spot_checks_total"] >= 15
    echo = audits.echo_audit()
    assert echo == load("echo_audit.json")
    assert echo["x19f_snr_matches_gstlal"] and echo["headline_network_snr"] == 78.6
    assert echo["preferred_pe"] == ["C00:IMRPhenomXPHM-SpinTaylor"] and not echo["xpnr_is_preferred"]
    assert all(h["match"] for h in echo["pinned_hashes"].values())
    assert echo["family_equals_GW150914_branch"] and echo["erratum21_totals"] == [64, 16, 8, 24]
    assert all(echo["x19f_strain_urls_listed"].values())


def test_hygiene_19f_record():
    hy = load("hygiene_19f.json")
    assert [hy["pytest"][k] for k in ("passed", "failed", "skipped", "warnings")] == [13, 0, 0, 0]
    assert hy["lean"]["exit"] == 0 and hy["lean"]["n_theorems"] == 7 and not hy["lean"]["sorry"]
    assert all(m["caught"] for m in hy["mutations"].values()) and len(hy["mutations"]) >= 3
    assert hy["mirror"]["diff_r_exit"] == 0 and hy["control_char_files"] == [] and hy["banned_token_files"] == []


def test_19f_handoff_live_mutations(tmp_path):
    blob = subprocess.run(["git", "archive", audits.TIP, "--", audits.DIR19F], cwd=audits.REPO,
                          capture_output=True, check=True).stdout
    with tarfile.open(fileobj=BytesIO(blob)) as tar:
        tar.extractall(tmp_path, filter="data")
    folder = tmp_path / audits.DIR19F
    spec = importlib.util.spec_from_file_location("handoff_19f_audit_copy", folder / "handoff.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    with (folder / "wave20_handoff.json").open() as handle:
        value = json.load(handle)
    mod.check_handoff(value)
    paths = [("reference_DM_over_rd", "LCDM"), ("critical_local_two_sided_sigma",),
             ("conditional_central_forecast", "A", "LCDM", "headline", "NEITHER_REJECTED"), ("planck_sigma",),
             ("echo", "network_snr")]
    for path in paths:
        bad = copy.deepcopy(value)
        cur = bad
        for k in path[:-1]:
            cur = cur[k]
        cur[path[-1]] = cur[path[-1]] + 1e-9
        with pytest.raises(AssertionError):
            mod.check_handoff(bad)


# ----------------------------------------------------------------------------- own handoff
def leaves(x, path=()):
    if isinstance(x, dict):
        for k, v in x.items():
            yield from leaves(v, path + (k,))
    elif isinstance(x, list):
        for k, v in enumerate(x):
            yield from leaves(v, path + (k,))
    else:
        yield path, x


def mutated(value):
    if isinstance(value, bool):
        return not value
    if isinstance(value, (int, float)):
        return value + (1e-9 if isinstance(value, float) else 1)
    if value is None:
        return 0
    return value + "x"


def test_own_handoff_every_leaf():
    value = load("x19f_audit_handoff.json")
    handoff.check_handoff(value)
    count = 0
    for path, leaf in leaves(value):
        bad = copy.deepcopy(value)
        cur = bad
        for k in path[:-1]:
            cur = cur[k]
        cur[path[-1]] = mutated(leaf)
        with pytest.raises(AssertionError):
            handoff.check_handoff(bad)
        count += 1
    assert count > 60


# ----------------------------------------------------------------------------- Lean
def lean_env():
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return env


def test_lean_compiles_clean():
    with (ROOT / "X19F.lean").open() as handle:
        src = handle.read()
    code = re.sub(r"/-.*?-/", "", src, flags=re.S)
    code = re.sub(r"--[^\n]*", "", code)
    assert "sorry" not in code and "native_decide" not in code and "Mathlib" not in code
    out = subprocess.run([LEAN, "X19F.lean"], cwd=ROOT, capture_output=True, text=True, env=lean_env())
    assert out.returncode == 0 and "warning" not in out.stdout + out.stderr and "error" not in out.stdout
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    lines = [ln for ln in out.stdout.splitlines() if "axioms" in ln]
    assert len(lines) == len(re.findall(r"^theorem\s", code, re.M)) == 11
    for ln in lines:
        if "depends on axioms" in ln:
            assert set(re.findall(r"\[(.*)\]", ln)[0].replace(" ", "").split(",")) <= allowed, ln


@pytest.mark.parametrize("old,new", [
    ("(1 - b) * (1 - b) = (r - 1) * (b * (1 - b))", "(1 - b) * (1 - b) = (r - 2) * (b * (1 - b))"),
    ("(20980771 / 1000000 : Rat) <", "(21200000 / 1000000 : Rat) <"),
    ("< (35 / 10) * (198141 / 1000000)", "< (344 / 100) * (198141 / 1000000)"),
    ("2 * 4 = (8 : Nat)", "2 * 4 = (7 : Nat)"),
    ("(ht : tail34 ≤ 338 / 1000000)", "(ht : tail34 ≤ 1400 / 1000000)"),
])
def test_lean_live_mutations(old, new):
    with (ROOT / "X19F.lean").open() as handle:
        src = handle.read()
    assert src.count(old) == 1
    out = subprocess.run([LEAN, "--stdin"], input=src.replace(old, new), capture_output=True, text=True,
                         env=lean_env())
    assert out.returncode != 0 and "error" in out.stdout


# ----------------------------------------------------------------------------- git
def test_own_ancestry():
    def anc(a, b):
        return subprocess.run(["git", "merge-base", "--is-ancestor", a, b], cwd=audits.REPO).returncode == 0
    assert anc(audits.BASE, "HEAD")
    for q in audits.QUARANTINE:
        assert not anc(q, "HEAD")
