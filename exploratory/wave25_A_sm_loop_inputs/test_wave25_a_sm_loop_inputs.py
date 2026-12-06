"""Gate tests T1-T8 for the Wave 25 Lane A SM light-spectrum inputs, with mutation tests.

Each check returns a list of error strings. Real tests require an empty list. Mutation tests
monkeypatch one input in spectrum_defs and require the same check to report an error, so the
checks are live by construction.

Run from this folder:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 \
  ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -m pytest -p no:cacheprovider -W error -v \
  test_wave25_a_sm_loop_inputs.py
"""
import functools
import hashlib
import json
import os
import sys
from fractions import Fraction as Fr

import mpmath as mp
import pytest

FOLDER = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, FOLDER)

import build_inputs as bi  # noqa: E402
import controls as ct  # noqa: E402
import spectrum_defs as d  # noqa: E402

BANNED = chr(111) + chr(114) + chr(120)  # the banned token, assembled at run time
SPEC_JSON = os.path.join(FOLDER, "sm_light_spectrum_v1.json")
SPEC_SHA = os.path.join(FOLDER, "sm_light_spectrum_v1.sha256.json")
CTRL_JSON = os.path.join(FOLDER, "controls.json")
CTRL_SHA = os.path.join(FOLDER, "controls.sha256.json")
GATE_JSON = os.path.join(FOLDER, "design_gate.json")
MANIFEST = os.path.join(FOLDER, "sources", "manifest.json")
DECISIONS = os.path.join(FOLDER, "decisions.tsv")
REPORT = os.path.join(FOLDER, "report.md")


def strict_load(path):
    with open(path, "r", encoding="utf-8") as fh:
        text = fh.read()

    def reject(token):
        raise ValueError("non-RFC-8259 constant " + token)

    return json.loads(text, parse_constant=reject)


def fs(x):
    x = Fr(x)
    return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


@functools.lru_cache(maxsize=1)
def schwinger_cached():
    return ct.schwinger_eh()


@functools.lru_cache(maxsize=1)
def committed_spec():
    return strict_load(SPEC_JSON)


@functools.lru_cache(maxsize=1)
def committed_controls():
    return strict_load(CTRL_JSON)


# ----------------------------------------------------------------------------- checks

def check_T1_inventory(mod=d):
    errs = []
    dirac = mod.DIRAC_SPECIES
    if len(dirac) != 9:
        errs.append(f"expected 9 Dirac species, got {len(dirac)}")
    names = {s["name"] for s in dirac}
    if names != {"e", "mu", "tau", "u", "d", "s", "c", "b", "t"}:
        errs.append(f"species names differ: {sorted(names)}")
    leptons = [s for s in dirac if s["kind"] == "lepton"]
    quarks = [s for s in dirac if s["kind"] == "quark"]
    if len(leptons) != 3 or any(s["nc"] != 1 for s in leptons):
        errs.append("lepton content or N_c is wrong")
    if len(quarks) != 6 or any(s["nc"] != 3 for s in quarks):
        errs.append("quark content or N_c is wrong")
    if sum(s["nc"] for s in dirac) != 21:
        errs.append("sum of N_c is not 21")
    if 2 * sum(s["nc"] for s in dirac) != 45 - 3:
        errs.append("charged Weyl count is not 45 - 3 = 42")
    return errs


def check_T2_dh(mod=d):
    errs = []
    if mod.DH_SPINOR_NUMERATORS != {"RF2": 5, "RicciFF": -26, "RiemFF": 2, "divF2": 24}:
        errs.append(f"eq. (1.6) numerators differ: {mod.DH_SPINOR_NUMERATORS}")
    if mod.DH_SPINOR_DIVISOR_IN_ALPHA_OVER_PI != 720:
        errs.append("eq. (1.6) divisor in alpha/pi units is not 720")
    unit = mod.spinor_dh_units_alpha_over_pi_per_nc_q2()
    expected = {"RF2": Fr(1, 144), "RicciFF": Fr(-13, 360), "RiemFF": Fr(1, 360), "divF2": Fr(1, 30)}
    for k, v in expected.items():
        if unit[k] != v:
            errs.append(f"DH {k}: {unit[k]} != {v}")
    return errs


def check_T2_json_species(doc, mod=d):
    errs = []
    entries = doc["dirac_species"]
    if len(entries) != len(mod.DIRAC_SPECIES):
        return ["species count in JSON differs from defs"]
    unit = mod.spinor_dh_units_alpha_over_pi_per_nc_q2()
    for entry, sp in zip(entries, mod.DIRAC_SPECIES):
        w = mod.nc_q2(sp)
        for k in ["RF2", "RicciFF", "RiemFF", "divF2"]:
            if entry["DH_units_alpha_over_pi_over_m2"][k] != fs(w * unit[k]):
                errs.append(f"{sp['name']} {k} JSON value wrong")
        if entry["N_c_Q2"] != fs(w):
            errs.append(f"{sp['name']} N_c Q2 JSON value wrong")
    return errs


def check_T3_eh(mod=d):
    errs = []
    if mod.EH_C1_PER_NCQ4 != Fr(1, 90):
        errs.append(f"c1 constant {mod.EH_C1_PER_NCQ4} != 1/90")
    if mod.EH_C2_PER_NCQ4 != Fr(7, 360):
        errs.append(f"c2 constant {mod.EH_C2_PER_NCQ4} != 7/360")
    sch = schwinger_cached()
    for name, ok in sch["checks"].items():
        if not ok:
            errs.append(f"Schwinger check failed: {name}")
    if sch["c1_per_N_c_Q4_units_alpha2_over_m4"] != fs(mod.EH_C1_PER_NCQ4):
        errs.append("Schwinger c1 disagrees with the constant")
    if sch["c2_per_N_c_Q4_units_alpha2_over_m4"] != fs(mod.EH_C2_PER_NCQ4):
        errs.append("Schwinger c2 disagrees with the constant")
    ext = ct.external_2408_03439()
    if not ext["spin_half_control"]["matches_schwinger_constants"]:
        errs.append("external spin-1/2 control (arXiv:2408.03439) disagrees with the constants")
    return errs


def check_T4_bw(mod=d):
    errs = []
    with mp.workdps(50):
        b = mp.mpf("1e-4")
        ratio = mod.bw_sigma_hat(4 / (1 - b**2)) / (mp.pi * b)
        if abs(ratio - 1) > mp.mpf("1e-6"):
            errs.append(f"threshold ratio {mp.nstr(ratio, 8)} is not 1")
        r = mp.mpf("1e8")
        rel = abs(mod.bw_sigma_hat(r) / ((4 * mp.pi / r) * (mp.log(r) - 1)) - 1)
        if rel > mp.mpf("1e-3"):
            errs.append(f"asymptotic relative error {mp.nstr(rel, 4)} exceeds 1e-3")
    return errs


def check_T5_sums(mod=d):
    errs = []
    s = mod.sums()
    if s["sum_nc"] != 21:
        errs.append("sum N_c")
    if s["sum_nc_q2"] != 8:
        errs.append(f"sum N_c Q^2 = {s['sum_nc_q2']}")
    if s["sum_nc_q4"] != Fr(44, 9):
        errs.append(f"sum N_c Q^4 = {s['sum_nc_q4']}")
    if s["heavy_names"] != ["tau", "c", "b", "t"]:
        errs.append(f"heavy set {s['heavy_names']}")
    if s["light_names"] != ["e", "mu", "u", "d", "s"]:
        errs.append(f"light set {s['light_names']}")
    if s["heavy_sum_nc_q2"] != 4 or s["heavy_sum_nc_q4"] != Fr(20, 9):
        errs.append("heavy sums differ from 4 and 20/9")
    if s["light_sum_nc_q2"] != 4 or s["light_sum_nc_q4"] != Fr(8, 3):
        errs.append("light sums differ from 4 and 8/3")
    return errs


def check_T6_normalization(mod=d):
    errs = []
    m1 = mod.m_gap_from_lambda(mp.mpf(1) / 1600)
    m2 = mod.m_gap_from_lambda(mp.mpf(1) / 100)
    if mp.nstr(m1, 3) != "3.05e+17":
        errs.append(f"gap at lambda=1/1600 is {mp.nstr(m1, 6)}")
    if mp.nstr(m2, 3) != "1.22e+18":
        errs.append(f"gap at lambda=1/100 is {mp.nstr(m2, 6)}")
    with mp.workdps(40):
        g = mod.g_from_m_pl()
        if abs(g / mp.mpf(mod.G_REF_GEV_MINUS2) - 1) > mp.mpf("1e-5"):
            errs.append("G = 1/M_Pl^2 differs from 6.70883e-39 beyond 5 digits")
    return errs


def check_T7_sectors(mod=d, doc=None):
    errs = []
    w = [s for s in mod.OPEN_SECTORS if s["name"] == "W+-"]
    if not w or w[0]["status"] != "OPEN":
        errs.append("W+- is not listed as OPEN")
    if any(s["name"] in {"W", "W+", "W-", "W+-"} for s in mod.DIRAC_SPECIES):
        errs.append("a W species appears in the Dirac table")
    if mod.CHARGED_PHYSICAL_SCALARS != []:
        errs.append("charged physical scalars declared")
    if doc is not None and not str(doc["sector_status"]["W_plus_minus"]).startswith("OPEN"):
        errs.append("JSON sector status for W is not OPEN")
    return errs


def check_json_matches_build(mod=d):
    built = json.loads(json.dumps(bi.build(), allow_nan=False))
    return [] if built == committed_spec() else ["sm_light_spectrum_v1.json differs from rebuild"]


def check_controls_match_build():
    built = json.loads(json.dumps(ct.build(), allow_nan=False))
    return [] if built == committed_controls() else ["controls.json differs from rebuild"]


def check_strict_json_tree(folder):
    errs = []
    for root, _dirs, files in os.walk(folder):
        for name in files:
            if name.endswith(".json"):
                try:
                    strict_load(os.path.join(root, name))
                except (ValueError, json.JSONDecodeError) as exc:
                    errs.append(f"non-strict JSON {name}: {exc}")
    return errs


def check_banned_token(folder):
    """Banned token absent from every path and every file, case-insensitively."""
    errs = []
    token = BANNED.lower()
    for root, dirs, files in os.walk(folder):
        for nm in list(dirs) + files:
            if token in os.path.relpath(os.path.join(root, nm), folder).lower():
                errs.append(f"banned token in path {nm}")
        for name in files:
            with open(os.path.join(root, name), "rb") as fh:
                if token.encode() in fh.read().lower():
                    errs.append(f"banned token in file {name}")
    return errs


def check_records():
    errs = []
    for rec_path, target in [(SPEC_SHA, SPEC_JSON), (CTRL_SHA, CTRL_JSON)]:
        rec = strict_load(rec_path)
        with open(target, "rb") as fh:
            digest = hashlib.sha256(fh.read()).hexdigest()
        if rec["sha256"] != digest:
            errs.append(f"sha256 record mismatch for {os.path.basename(target)}")
    man = strict_load(MANIFEST)
    for entry in man["entries"]:
        with open(os.path.join(FOLDER, entry["local_path"]), "rb") as fh:
            raw = fh.read()
        if hashlib.sha256(raw).hexdigest() != entry["sha256"]:
            errs.append(f"source hash mismatch for {entry['id']}")
        if len(raw) != entry["bytes"]:
            errs.append(f"source byte count mismatch for {entry['id']}")
    return errs


def check_gate_status():
    errs = []
    gate = strict_load(GATE_JSON)
    if gate["status"] != "FROZEN_BEFORE_COMPUTATION":
        errs.append("gate not marked frozen")
    if [t["id"] for t in gate["tasks"]] != [f"T{i}" for i in range(1, 9)]:
        errs.append("gate tasks T1 to T8 missing or reordered")
    return errs


def check_T8_hygiene():
    return (check_strict_json_tree(FOLDER) + check_banned_token(FOLDER)
            + check_records() + check_gate_status())


def check_decisions_tsv(path=DECISIONS):
    errs = []
    if not os.path.exists(path):
        return ["decisions.tsv missing"]
    with open(path, "r", encoding="utf-8") as fh:
        rows = [ln.rstrip("\n") for ln in fh if ln.strip()]
    if not rows or not rows[0].startswith("id\t"):
        errs.append("decisions.tsv header missing")
    if len(rows) != len(set(rows)):
        errs.append("decisions.tsv has duplicate rows")
    return errs


def check_report(path=REPORT):
    if not os.path.exists(path):
        return ["report.md missing"]
    with open(path, "r", encoding="utf-8") as fh:
        text = fh.read()
    return [] if "Honest Open Limits" in text else ["report.md lacks Honest Open Limits"]


# ----------------------------------------------------------------------------- real tests

@pytest.fixture(scope="session", autouse=True)
def _drop_bytecode_after_session():
    yield
    for root, dirs, files in os.walk(FOLDER):
        for name in files:
            if name.endswith(".pyc"):
                os.remove(os.path.join(root, name))
        for dname in dirs:
            if dname == "__pycache__":
                pdir = os.path.join(root, dname)
                for name in os.listdir(pdir):
                    os.remove(os.path.join(pdir, name))
                os.rmdir(pdir)


def test_T1_species_inventory():
    assert check_T1_inventory() == []


def test_T2_dh_coefficients_from_eq_1_6():
    assert check_T2_dh() == []
    assert check_T2_json_species(committed_spec()) == []


def test_T3_euler_heisenberg_by_schwinger():
    assert check_T3_eh() == []


def test_T4_breit_wheeler_limits():
    assert check_T4_bw() == []


def test_T5_exact_sums_and_split():
    assert check_T5_sums() == []


def test_T6_normalization_window():
    assert check_T6_normalization() == []


def test_T7_w_and_neutral_declared():
    assert check_T7_sectors(doc=committed_spec()) == []


def test_T8_hygiene_and_records():
    assert check_T8_hygiene() == []
    assert check_decisions_tsv() == []
    assert check_report() == []


def test_committed_json_is_rebuilt_exactly():
    assert check_json_matches_build() == []


def test_committed_controls_are_rebuilt_exactly():
    assert check_controls_match_build() == []


# ----------------------------------------------------------------------------- mutation tests

def test_mutation_T1_dropping_a_species_is_caught(monkeypatch):
    monkeypatch.setattr(d, "DIRAC_SPECIES", [s for s in d.DIRAC_SPECIES if s["name"] != "t"])
    assert check_T1_inventory() != []


def test_mutation_T2_changed_numerator_is_caught(monkeypatch):
    monkeypatch.setitem(d.DH_SPINOR_NUMERATORS, "RicciFF", -25)
    assert check_T2_dh() != []


def test_mutation_T2_changed_json_entry_is_caught(monkeypatch):
    doc = json.loads(json.dumps(committed_spec()))
    doc["dirac_species"][0]["DH_units_alpha_over_pi_over_m2"]["RF2"] = "1/145"
    assert check_T2_json_species(doc) != []


def test_mutation_T3_changed_c2_is_caught(monkeypatch):
    monkeypatch.setattr(d, "EH_C2_PER_NCQ4", Fr(7, 361))
    assert check_T3_eh() != []


def test_mutation_T4_changed_breit_wheeler_prefactor_is_caught(monkeypatch):
    monkeypatch.setattr(d, "BW_PREFACTOR", 1)
    assert check_T4_bw() != []


def test_mutation_T5_moving_charm_to_light_is_caught(monkeypatch):
    mutated = []
    for sp in d.DIRAC_SPECIES:
        sp = dict(sp)
        if sp["name"] == "c":
            sp["mass_gev"] = "0.5"
        mutated.append(sp)
    monkeypatch.setattr(d, "DIRAC_SPECIES", mutated)
    assert check_T5_sums() != []


def test_mutation_T6_changed_planck_mass_is_caught(monkeypatch):
    monkeypatch.setattr(d, "M_PL_GEV", "1.0e19")
    assert check_T6_normalization() != []


def test_mutation_T7_dropping_w_from_open_list_is_caught(monkeypatch):
    monkeypatch.setattr(d, "OPEN_SECTORS", [])
    assert check_T7_sectors() != []


def test_mutation_T7_charged_scalar_is_caught(monkeypatch):
    monkeypatch.setattr(d, "CHARGED_PHYSICAL_SCALARS", ["phi+"])
    assert check_T7_sectors() != []


def test_mutation_build_changes_when_planck_mass_changes(monkeypatch):
    monkeypatch.setattr(d, "M_PL_GEV", "1.0e19")
    assert check_json_matches_build() != []


def test_mutation_T8_nan_in_json_is_rejected(tmp_path):
    bad = tmp_path / "bad.json"
    bad.write_text('{"x": NaN}', encoding="utf-8")
    with pytest.raises(ValueError):
        strict_load(str(bad))


def test_mutation_T8_banned_token_is_detected(tmp_path):
    (tmp_path / "note.txt").write_text("contains the token " + BANNED.upper(), encoding="utf-8")
    sub = tmp_path / ("x" + BANNED + "y")
    sub.mkdir()
    errs = check_banned_token(str(tmp_path))
    assert any("in file note.txt" in e for e in errs)
    assert any("in path" in e for e in errs)


def test_mutation_T8_tampered_record_is_detected(monkeypatch, tmp_path):
    fake = tmp_path / "rec.json"
    fake.write_text(json.dumps({"sha256": "0" * 64}), encoding="utf-8")
    monkeypatch.setattr(sys.modules[__name__], "SPEC_SHA", str(fake))
    assert any("sha256 record mismatch" in e for e in check_records())


def test_mutation_T8_strict_json_tree_rejects_nan(tmp_path):
    (tmp_path / "bad.json").write_text('{"x": Infinity}', encoding="utf-8")
    assert check_strict_json_tree(str(tmp_path)) != []
