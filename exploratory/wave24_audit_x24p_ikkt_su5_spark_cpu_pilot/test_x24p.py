"""X24P deliverable tests: headline numbers, handoff leaf mutations, kernel/portability checks,
radial-quantile replay, frozen files, Lean status and hygiene.

    pytest -p no:cacheprovider -W error -v
"""
import copy
import csv
import hashlib
import json
import math
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analysis as AN  # noqa: E402
import estimators as E  # noqa: E402
import handoff as H  # noqa: E402
import verdict as V  # noqa: E402

A = json.loads((HERE / "results" / "analysis.json").read_text())
HO = json.loads((HERE / "wave24_handoff.json").read_text())
DESIGN = json.loads((HERE / "audit_design.json").read_text())
FROZEN_SHA = {"audit_design.json": "audit_design.json", "verdict.py": "verdict.py"}
TASK0 = "81c9ef556f2667982a55711d0d48b8b55289eaa2"
BANNED = bytes([111, 114, 120]).decode()
IDS = ("msg" + "_").encode()
TEXT_SUFFIXES = {".py", ".json", ".jsonl", ".tsv", ".md", ".lean", ".sh", ".txt", ".log"}


@pytest.fixture(scope="session", autouse=True)
def _teardown_bytecode():
    yield
    for p in HERE.rglob("__pycache__"):
        shutil.rmtree(p, ignore_errors=True)
    for p in HERE.rglob("*.pyc"):
        p.unlink()


def files():
    return [p for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts and p.suffix != ".pyc"]


# ---------------------------------------------------------------- frozen Task 0 files
def git_blob(path):
    try:
        out = subprocess.run(["git", "show", f"{TASK0}:exploratory/{HERE.name}/{path}"], cwd=HERE,
                             capture_output=True, check=True)
    except (subprocess.CalledProcessError, FileNotFoundError):
        return None
    return out.stdout


@pytest.mark.parametrize("name", sorted(FROZEN_SHA))
def test_frozen_files_byte_identical(name):
    recorded = json.loads((HERE / "results" / "frozen_sha256.json").read_text())
    assert hashlib.sha256((HERE / name).read_bytes()).hexdigest() == recorded[name]
    blob = git_blob(name)
    if blob is not None:
        assert blob == (HERE / name).read_bytes()


# ---------------------------------------------------------------- verdict and grades
def test_verdict_recomputed_from_grades():
    assert V.reduce_all(A["grades"]) == A["verdict"]
    assert HO["verdict"] == A["verdict"]


def test_regrade_same_as_claimed():
    assert A["regrade"]["grades"] == DESIGN["target"]["claimed_grades"]
    assert A["regrade"]["reducer_24p"] == "SU5-MARGINAL"


@pytest.mark.parametrize("block,item,new,field", [
    ("dynamics", "b_scaling", "PASS", "dynamics"),
    ("radial", "c_equil", "FAIL", "radial"),
    ("procedural", "d10", "CLEAN", "procedural"),
    ("overall", "a_chain", "FAIL", "overall"),
])
def test_grade_mutation_flips_label(block, item, new, field):
    g = copy.deepcopy(A["grades"])
    assert g[block][item] != new
    g[block][item] = new
    assert V.reduce_all(g)[field] != A["verdict"][field]


# ---------------------------------------------------------------- headline numbers
def test_pooled_24p_phase_reproduced():
    m, s = A["probe_c"]["pooled_phase_modulus_doubled"]
    assert abs(m - 0.2137) < 5e-5 and abs(s - 0.0275) < 5e-5


def test_identity_check_tolerance():
    ident = A["probe_c"]["identity"]
    assert ident["grade"] == "PASS" and ident["max_abs_number_diff"] <= 1e-9 and ident["compared_numbers"] >= 300


def test_claimed_numbers_match_archive_recomputation():
    st, cl = A["probe_c"]["starts"], DESIGN["target"]["claimed_numbers"]
    for s in ("spread", "near-commuting"):
        assert st[s]["n_post"] == cl[s]["n_post"] and st[s]["B"] == cl[s]["B"] and st[s]["K"] == cl[s]["K"]
        assert abs(st[s]["tau_max"] - cl[s]["tau_max"]) < 0.005
        assert abs(st[s]["nominal"]["SNR_meas"] - cl[s]["snr_nominal"]) < 0.005
        assert abs(st[s]["node_flag_rate"] - cl[s]["node_flag_rate"]) < 5e-4
        assert st[s]["windings"] == cl[s]["windings"]
    assert abs(A["probe_c"]["cuts"][0] - cl["radial_cut_95"]) < 5e-5
    assert abs(A["probe_c"]["cross_start_z"]["pq_lambda2"] - cl["cross_start_pq_lambda2_z"]) < 5e-4


def test_ledger_arithmetic_24p():
    assert abs(A["probe_e"]["ledger_core_s"] - 5625.930) <= 0.001 and A["probe_e"]["ledger_rows"] == 30


def test_tail_association_sign_and_size():
    c = A["probe_c"]["c_assoc"]
    assert c["z"] >= 3 and all(v["tail_minus_bulk"] > 0 for v in c["per_start"].values())


def test_probe_a_tolerances():
    pa = A["probe_a"]
    assert pa["a_fixed"] == "PASS" and pa["max_fixed_external"] <= 1e-12 and pa["n_chain_configs"] >= 10
    assert all(c["internal_ok"] for c in pa["chain_configs"])


def test_probe_b_reversibility_and_scaling_rule():
    pb = A["probe_b"]
    assert pb["max_rev"]["rev_dx"] <= 1e-8 and pb["max_rev"]["rev_dH"] <= 1e-7
    frac = pb["dH_ratio_high"]["fraction_in_1.5_10"]
    assert (pb["b_scaling"] == "FAIL") == (not (2.5 <= pb["dH_ratio_high"]["median"] <= 6.5 and frac >= 0.75
                                                and 2.5 <= pb["endpoint_ratio_high"]["median"] <= 6.5))


def test_probe_d_grade_rule():
    pd = A["probe_d"]
    if pd.get("phase_modulus") is None:
        assert pd["d_phase"] == "OPEN"
        return
    z = (pd["phase_modulus"][0] - 0.2137) / math.hypot(pd["phase_modulus"][1], 0.0275)
    assert abs(z - pd["z_vs_24p"]) < 1e-12
    expect = "OPEN" if not pd["qualified"] else ("PASS" if abs(z) <= 2.5 else "TENSION" if abs(z) <= 3.5 else "FAIL")
    assert pd["d_phase"] == expect


# ---------------------------------------------------------------- radial-quantile replay
def test_radial_bins_replay_from_archives():
    chains, _, _ = AN.load_24p()
    pooled = np.concatenate([chains[s]["obs"][:, AN.RADIUS] for s in AN.STARTS])
    for b in A["probe_c"]["radial_bins"]:
        lo, hi = np.quantile(pooled, b["quantiles"])
        assert abs(lo - b["radius_range"][0]) < 1e-12 and abs(hi - b["radius_range"][1]) < 1e-12
    counts = sum(b["pooled"]["n"] for b in A["probe_c"]["radial_bins"])
    assert counts == len(pooled)
    re_w = [b["pooled"]["phase_re"] for b in A["probe_c"]["radial_bins"]]
    assert re_w == sorted(re_w)


def test_estimator_mutation_detected():
    chains, _, _ = AN.load_24p()
    ch = chains["spread"]
    _, tmax, B = E.block_rule(ch["phase"], ch["obs"])
    assert B == A["probe_c"]["starts"]["spread"]["B"]
    flipped = ch["phase"].copy()
    flipped[:100] *= -1
    _, _, B2 = E.block_rule(flipped, ch["obs"])
    est = E.summarize(E.blocked(flipped, ch["obs"], 2 * B2), 1.0)
    assert abs(est["observables"]["phase_modulus"][0]
               - A["probe_c"]["starts"]["spread"]["doubled"]["observables"]["phase_modulus"][0]) > 1e-3


def test_archive_hashes_match_target_blobs():
    proc = json.loads((HERE / "results" / "procedural.json").read_text())
    for name, digest in proc["target_blobs"].items():
        local = HERE / "archive24p" / Path(name).name
        if local.exists():
            assert hashlib.sha256(local.read_bytes()).hexdigest() == digest


def test_spark_outputs_match_manifests():
    for d in sorted((HERE / "results").glob("spark_s*")):
        man = json.loads((d / "recovered.json").read_text())
        assert not man["problems"]
        for name, meta in man["files"].items():
            assert hashlib.sha256((d / name).read_bytes()).hexdigest() == meta["sha256"]


def test_spark_admission_and_portability():
    for d in sorted((HERE / "results").glob("spark_s*")):
        man = json.loads((d / "recovered.json").read_text())
        for adm in man["admission"]:
            assert adm["host"] == "spark-0808" and adm["arch"] == "aarch64"
            assert adm["load1"] <= 16.0 and adm["mem_avail_gb"] >= adm["mem_floor_gb"] >= 1.0
            assert (adm["python"], adm["numpy"], adm["scipy"]) == ("3.12.3", "1.26.4", "1.11.4")
            assert all(v == "1" for v in adm["threads"].values())
        for row in man["ledger"]:
            assert row["gpu"] is False and row["paid_usd"] == 0 and row["threads"] == 1


# ---------------------------------------------------------------- handoff consistency
def leaves(obj, path=()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from leaves(v, path + (k,))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from leaves(v, path + (i,))
    else:
        yield path, obj


def test_handoff_rebuild_exact():
    assert H.build() == HO


def test_handoff_every_leaf_mutation_detected():
    rebuilt = H.build()
    n = 0
    for path, value in leaves(HO):
        mutated = copy.deepcopy(HO)
        node = mutated
        for k in path[:-1]:
            node = node[k]
        if isinstance(value, bool):
            node[path[-1]] = not value
        elif isinstance(value, (int, float)):
            node[path[-1]] = value + 1
        elif isinstance(value, str):
            node[path[-1]] = value + "x"
        else:
            node[path[-1]] = 0
        assert mutated != rebuilt, path
        n += 1
    assert n > 50


def test_findings_tally_and_ids():
    with open(HERE / "findings.tsv", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert {r["severity"] for r in rows} <= set(H.SEVERITIES)
    ids = [r["id"] for r in rows]
    assert len(ids) == len(set(ids))
    for p in ("P01", "P02", "P03", "P04", "P05", "P06", "P07", "P08", "P09", "P11", "P12", "P16"):
        assert p in ids
    assert HO["severity_tally"] == {s: sum(r["severity"] == s for r in rows) for s in H.SEVERITIES}


def test_budget_within_caps():
    b = HO["budget"]
    assert b["within_caps"] and b["total_core_s"] <= 9000 and b["paid_usd"] == 0 and not b["gpu_launched"]


def test_decisions_no_duplicates():
    lines = (HERE / "decisions.tsv").read_text().splitlines()
    assert len(lines) == len(set(lines)) and len(lines) > 10
    ids = [ln.split("\t")[0] for ln in lines[1:]]
    assert len(ids) == len(set(ids))


def test_report_structure():
    text = (HERE / "report.md").read_text()
    assert "## Certified" in text and "## Numerical" in text
    assert text.rstrip().split("\n## ")[-1].startswith("Honest Open Limits")
    for label in A["verdict"].values():
        assert label in text
    for sev in H.SEVERITIES:
        assert sev in text


def test_sources_verified():
    with open(HERE / "sources.tsv", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    arxiv = [r for r in rows if r["kind"] == "arXiv"]
    assert {r["id"] for r in arxiv} == {"2411.18678", "hep-th/0003223", "1509.05079", "1204.3243", "hep-th/0103159"}
    assert all("alphaXiv" in r["verified_via"] for r in arxiv)


# ---------------------------------------------------------------- Lean
def test_lean_status():
    st = json.loads((HERE / "results" / "lean_status.json").read_text())
    assert st["pass"] and st["warnings"] == 0 and st["sorry"] == 0 and st["native_decide"] == 0
    assert set(st["axioms"]) <= {"propext", "Classical.choice", "Quot.sound"} and st["live_mutations"] >= 3
    text = (HERE / "Audit.lean").read_text()
    assert "sorry" not in text and "native_decide" not in text and not re.search(r"^import ", text, re.M)


# ---------------------------------------------------------------- hygiene
def test_json_strict():
    for p in files():
        if p.suffix == ".json":
            json.loads(p.read_text(), parse_constant=lambda c: pytest.fail(f"{p}: {c}"))
        if p.suffix == ".jsonl":
            for line in p.read_text().splitlines():
                json.loads(line, parse_constant=lambda c: pytest.fail(f"{p}: {c}"))


def test_no_banned_token_or_ids_or_control_bytes():
    for p in files():
        raw = p.read_bytes()
        datas = [raw]
        if p.suffix == ".npz":
            z = np.load(p, allow_pickle=False)
            datas += [z[k].tobytes() for k in z.files]
            datas += [str(z[k]).encode() for k in z.files if z[k].dtype.kind == "U"]
        for data in datas:
            assert BANNED.encode() not in data.lower(), p
            assert IDS not in data, p
        if p.suffix in TEXT_SUFFIXES:
            text = raw.decode("utf-8")
            assert not any((ord(c) < 32 and c not in "\n\t") or ord(c) == 127 for c in text), p


def test_npz_lossless_no_pickle():
    for p in files():
        if p.suffix == ".npz":
            z = np.load(p, allow_pickle=False)
            assert all(z[k].dtype != object for k in z.files)


def test_figures_fonts_and_files():
    figs = HERE / "figures"
    names = {p.stem for p in figs.glob("*.png")}
    assert names == {p.stem for p in figs.glob("*.pdf")} and len(names) >= 3
    pdffonts = Path("/opt/homebrew/bin/pdffonts")
    for pdf in figs.glob("*.pdf"):
        if pdffonts.exists():
            out = subprocess.run([str(pdffonts), str(pdf)], capture_output=True, text=True, check=True).stdout
            fonts = {ln.split()[0].split("+")[-1] for ln in out.splitlines()[2:] if ln.strip()}
            assert fonts and fonts <= {"ArialMT", "Arial-BoldMT"}, (pdf, fonts)
    src = (HERE / "figures.py").read_text()
    assert "$" not in src
    for png in figs.glob("*.png"):
        head = png.read_bytes()[:64]
        assert head.startswith(b"\x89PNG")


def test_png_dpi_300():
    import struct
    for png in (HERE / "figures").glob("*.png"):
        data = png.read_bytes()
        i = data.find(b"pHYs")
        assert i > 0
        x, y, unit = struct.unpack(">IIB", data[i + 4:i + 13])
        assert unit == 1 and round(x * 0.0254) == 300 and round(y * 0.0254) == 300


def test_never_copied_24p_code():
    names = {p.name for p in files()}
    assert "sampler.py" not in names and not (HERE / "kernel").exists()
    for p in files():
        if p.suffix == ".py":
            text = p.read_text()
            assert ("from kernel" + ".model") not in text and ("import " + "sampler") not in text
