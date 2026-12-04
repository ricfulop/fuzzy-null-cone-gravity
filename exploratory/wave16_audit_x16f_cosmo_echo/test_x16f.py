"""X16F audit checks: hygiene contract, headline numbers and mutation tests.

Run from this folder:  pytest -p no:cacheprovider -W error -v test_x16f.py
"""
import csv
import json
import re
import subprocess
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
BANNED = re.compile("".join(chr(k) for k in (111, 114, 120)), re.IGNORECASE)
TEXT = {".py", ".md", ".lean", ".tsv", ".json", ".txt", ".gitignore"}
PDFFONTS = "/opt/homebrew/bin/pdffonts"


def strict_load(path):
    def bad(token):
        raise ValueError(f"non-RFC-8259 constant {token}")
    return json.loads(Path(path).read_text(), parse_constant=bad)


def read(name):
    return strict_load(HERE / name)


def files():
    return [p for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts and p.suffix != ".pyc"]


@pytest.fixture(scope="session", autouse=True)
def remove_bytecode():
    yield
    for p in HERE.rglob("*.pyc"):
        p.unlink()
    for d in sorted(HERE.rglob("__pycache__"), key=lambda q: len(q.parts), reverse=True):
        d.rmdir()


# ---------------------------------------------------------------- hygiene

def test_banned_token_absent_everywhere():
    for p in files():
        assert not BANNED.search(p.relative_to(HERE).as_posix()), p
        if p.suffix in TEXT or p.name == ".gitignore":
            assert not BANNED.search(p.read_text()), p.name


def test_all_json_is_strict():
    names = [p for p in files() if p.suffix == ".json"]
    assert len(names) >= 9
    for p in names:
        strict_load(p)


def test_strict_loader_rejects_nan_mutation(tmp_path):
    bad = tmp_path / "bad.json"
    bad.write_text('{"x": NaN}')
    with pytest.raises(ValueError):
        strict_load(bad)


def test_no_raw_strain_and_size_cap():
    for p in files():
        assert p.suffix.lower() not in {".hdf5", ".h5", ".gwf", ".npz"}, p
        assert p.stat().st_size < 50 * 1024 * 1024, p


def test_manifest_pins():
    man = read("data_manifest.json")
    assert len(man) >= 17
    for name, e in man.items():
        assert e["url"].startswith("https://") and re.fullmatch("[0-9a-f]{64}", e["sha256"]), name
        assert e["location"] in {"hub", "downloads"}
    attempts = read("long_strain_attempts.json")
    assert attempts["obtained"] == [] or all(re.fullmatch("[0-9a-f]{64}", x["sha256"]) for x in attempts["obtained"])
    assert len(attempts["urls"]) == 10


def test_decisions_unique():
    with (HERE / "decisions.tsv").open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) >= 15
    assert len(rows) == len({tuple(r.values()) for r in rows}) == len({r["id"] for r in rows})


def test_report_structure():
    text = (HERE / "report.md").read_text()
    for word in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN", "Certified", "Numerical",
                 "SURVIVES", "WEAKENS", "ARTEFACT", "Binding errata"):
        assert word in text, word
    assert text.rstrip().rsplit("\n## ", 1)[1].startswith("Honest Open Limits")
    assert "@@" not in text and "TBD" not in text


@pytest.mark.parametrize("stem", ["echo_gate_artefact", "phantom_calibration"])
def test_figures_arial_300dpi(stem):
    from PIL import Image
    with Image.open(HERE / "figures" / f"{stem}.png") as img:
        assert img.info["dpi"][0] == pytest.approx(300, abs=0.01)
        assert img.width >= 1800
    out = subprocess.check_output([PDFFONTS, str(HERE / "figures" / f"{stem}.pdf")], text=True).splitlines()[2:]
    fonts = {line.split()[0].split("+")[-1] for line in out}
    assert fonts and fonts <= {"ArialMT", "Arial-BoldMT"}


# ---------------------------------------------------------------- echo

def check_replicate(rep):
    assert rep["abs_diff_gated"] < 1e-9 and rep["abs_diff_ungated"] < 1e-9
    r = rep["rank_gated_vs_ungated_bg_4096"]
    assert (r["exceedances"], r["trials"]) == (12, 4096)
    assert r["p"] == pytest.approx(13 / 4097, rel=1e-12)


def test_echo_replicates_16f_exactly():
    check_replicate(read("echo_audit_results.json")["GW150914"]["replicate"])


def test_echo_replicate_mutation_is_caught():
    rep = read("echo_audit_results.json")["GW150914"]["replicate"]
    mutated = json.loads(json.dumps(rep))
    mutated["rank_gated_vs_ungated_bg_4096"]["exceedances"] += 1
    with pytest.raises(AssertionError):
        check_replicate(mutated)


def test_gw150914_rank_is_a_gate_artefact():
    e = read("echo_audit_results.json")["GW150914"]
    d = e["domains"]
    assert d["raw"]["gated_vs_ungated_bg"]["p"] < 0.005            # 16F's construction
    for kind in ("raw", "highpass", "whitened", "notched"):
        assert d[kind]["gated_vs_gate_matched_bg"]["p"] > 0.2, kind  # exchangeable gating
    assert d["raw"]["gate_inflation_median"] > 8.0
    assert abs(d["whitened"]["gate_inflation_median"]) < 1.0
    assert all(s["gate_matched_rank"]["p"] > 0.2 for s in e["gate_width_scan"])
    ind = e["independence"]
    assert ind["independent_per_detector"] == 19 and ind["min_resolvable_p"] == pytest.approx(0.05)


def test_ringdown_subtraction_fit_and_rank():
    v = read("echo_audit_results.json")["GW150914"]["ringdown_subtraction"]
    assert v["fit_window_s"] == pytest.approx(0.12)
    for scale, var in v["variants"].items():
        h1, l1 = var["fits"]
        assert h1["snr"] > 15 and l1["snr"] > 10, scale
        assert abs(h1["time_shift_ms"]) < 45 and abs(l1["time_shift_ms"]) < 45
        assert "fitted IMR peak" in var["merger_power_window"]
        before, after = var["merger_peak_power_before_after"]
        assert after < 0.2 * before
        assert var["raw"]["ungated_rank"]["p"] > 0.1
        assert var["raw"]["gated_vs_gate_matched"]["p"] > 0.1


def test_look_elsewhere_arithmetic():
    le = read("echo_audit_results.json")["look_elsewhere"]
    p = le["nominal_min_p"]
    assert le["sidak_two_events"] == pytest.approx(1 - (1 - p) ** 2, rel=1e-12)
    assert le["sidak_two_events"] <= le["bonferroni_two_events"]
    assert le["sidak_two_events"] == pytest.approx(106353 / 16785409, rel=1e-12)


# ---------------------------------------------------------------- cosmology

def test_planck_reference_loglikes():
    ref = read("cosmo_fit_results.json")["reference_loglikes"]
    got = [ref["TTTEEE"], ref["TT"], ref["TTTEEE_plus_lowTT"]]
    assert got == pytest.approx(ref["planck_lite_py_published"], abs=1e-8)


@pytest.mark.parametrize("sn", ["DES-SN5YR", "Pantheon+"])
def test_profile_bookkeeping(sn):
    r = read("cosmo_fit_results.json")[f"{sn}|TTTEEE|AL_free=False|wave15|acc=1.0"]
    assert r["Q"] == pytest.approx(r["nonphantom"]["chi2"] - r["CPL"]["chi2"], abs=1e-9)
    assert r["Q"] >= 0
    assert r["CPL"]["chi2"] <= r["nonphantom"]["chi2"] <= r["LCDM"]["chi2"] + 1e-6
    w0, wa = r["nonphantom"]["w0_wa"]
    assert w0 >= -1 - 1e-9 and w0 + wa >= -1 - 1e-9
    assert sum(r["Q_by_component"].values()) == pytest.approx(r["Q"], abs=1e-6)


def test_headline_q_values():
    r = read("cosmo_fit_results.json")
    des = r["DES-SN5YR|TTTEEE|AL_free=False|wave15|acc=1.0"]["Q"]
    pp = r["Pantheon+|TTTEEE|AL_free=False|wave15|acc=1.0"]["Q"]
    assert 11.5 < des < 14.0 and 6.0 < pp < 8.5          # independent reproduction of 16F's 12.84 / 7.20


def test_calibration_records():
    c = read("cosmo_calibration_results.json")
    for sn in ("DES-SN5YR", "Pantheon+"):
        res = c[sn]
        assert set(res["nulls"]) >= {"Lambda_corner", "constrained_fit"}
        for v in res["nulls"].values():
            k, n = v["Q_exact"]["exceed"], c["nsim"]
            assert v["Q_exact"]["p"] == pytest.approx((k + 1) / (n + 1))
        assert res["sup_p_over_tested_nulls"] == max(v["Q_exact"]["p"] for v in res["nulls"].values())
        w = res["chibar2_weights_0_1_2"]
        assert sum(w) == pytest.approx(1.0)


def test_compressed_decomposition_records():
    c = read("cosmo_compressed_results.json")
    fits = read("cosmo_fit_results.json")
    for sn in ("DES-SN5YR", "Pantheon+"):
        for prior in ("none_BBN", "compressed", "compressed_diag_only"):
            r = c[f"{sn}|{prior}"]
            assert r["Q"] == pytest.approx(r["nonphantom"]["chi2"] - r["CPL"]["chi2"], abs=1e-9)
            assert r["Q"] >= -1e-6
        full = fits[f"{sn}|TTTEEE|AL_free=False|wave15|acc=1.0"]["Q"]
        assert c[f"{sn}|none_BBN"]["Q"] < 2.0 < c[f"{sn}|compressed"]["Q"] < full   # restoration ordering
    assert c["DES-SN5YR|none_BBN"]["Q"] == pytest.approx(1.64, abs=0.15)       # Wave 15 no-CMB value
    assert c["DES-SN5YR|compressed"]["Q"] == pytest.approx(10.69, abs=0.3)     # Wave 15 compressed value


def test_robustness_variants_and_lensing_amplitude():
    r = read("cosmo_fit_results.json")
    for sn, lo, hi in (("DES-SN5YR", 9.0, 9.8), ("Pantheon+", 4.4, 5.1)):
        assert lo < r[f"{sn}|TT|AL_free=False|wave15|acc=1.0"]["Q"] < hi        # 16F: 9.388 / 4.712
        fixed = r[f"{sn}|TTTEEE|AL_free=False|wave15|acc=1.0"]
        free = r[f"{sn}|TTTEEE|AL_free=True|wave15|acc=1.0"]
        for m in ("LCDM", "nonphantom", "CPL"):
            assert free[m]["chi2"] <= fixed[m]["chi2"] + 1e-6                    # nesting
            assert 1.1 < free[m]["A_L"] < 1.3
            chi2s = [s["chi2"] for s in free[m]["starts"]]
            assert max(chi2s) - min(chi2s) < 1e-3                                 # starts agree
        assert free["Q"] < 0.5 * fixed["Q"]                                       # finding A09
    base = r["DES-SN5YR|TTTEEE|AL_free=False|wave15|acc=1.0"]["Q"]
    assert r["DES-SN5YR|TTTEEE|AL_free=False|tight|acc=1.0"]["Q"] == pytest.approx(base, abs=1e-3)
    assert r["DES-SN5YR|TTTEEE|AL_free=False|wave15|acc=1.4"]["Q"] == pytest.approx(12.717, abs=0.1)


def test_relay_16e_delay_comparison():
    r = read("relay_16e_delay.json")
    assert len(r["caveats_verbatim"]) >= 5 and "not a prediction" in r["status_note"]
    g, h = r["events"]["GW150914"], r["events"]["GW190519_153544"]
    assert g["gated_peak_inside_valid_planck_range"] and g["valid_range_inside_16F_search_window"]
    assert not h["gated_peak_inside_valid_planck_range"]
    assert 0.010 < g["imr_peak_minus_event_gps_s"]["H1"] < 0.030
    assert 0.060 < h["imr_peak_minus_event_gps_s"]["H1"] < 0.090                 # finding A03


def test_emulator_validation_against_exact_profiles():
    rows = read("cosmo_calibration_results.json")["validation"]
    assert len(rows) == 4
    for r in rows:
        assert r["difference"] == pytest.approx(r["emulator_chi2"] - r["exact_profile_chi2"], abs=1e-9)
        assert abs(r["difference"]) < 0.1


# ---------------------------------------------------------------- dossier, replay, Lean

def test_dossier_check():
    d = read("dossier_check_results.json")
    assert d["strict_json"] is True and d["labels"] == ["phenomenological"]
    sev = [(f["severity"], f["entry"]) for f in d["findings"]]
    assert ("MAJOR", "echo-GW150914") in sev
    assert ("VERIFIED_PASS", "wz-DES-SN5YR") in sev


def test_hygiene_replay():
    h = read("hygiene_replay_results.json")
    assert h["clean_pytest"]["exit"] == 0
    assert h["clean_pytest"]["counts"].get("failed", 0) == 0 and h["clean_pytest"]["counts"].get("skipped", 0) == 0
    assert h["lean"]["exit"] == 0 and h["lean"]["warnings"] == 0
    assert set(h["lean"]["axioms"]) <= {"propext", "Classical.choice", "Quot.sound"}
    rows = {m["mutation"]: m["killed"] for m in h["input_mutations"]}
    assert len(rows) == 7 and sum(rows.values()) >= 3


def test_lean_audit_file():
    lr = read("lean_results.json")
    assert lr["exit"] == 0 and lr["warnings"] == 0 and lr["errors"] == 0
    assert not lr["sorry"] and not lr["native_decide"] and lr["axioms_allowed"]
    assert lr["theorems"] == 7 and len(lr["mutations"]) >= 3 and lr["all_killed"]
