"""Replay evidence, exercise decisive mutations and check archived hygiene."""
from copy import deepcopy
import csv
import json
from pathlib import Path
import re
import subprocess
from zipfile import ZipFile

import numpy as np
import pytest

from analysis import analyze, diagnose, scaling
from blocked import CONF, OBS, block_rule, estimate, summary
from handoff import construct
from kernel.check import FIELDS, grade
from kernel.model import generators, weyl
from kernel.reference import gamma_matrices
from recover import read as recover
from reproduce import check, compare, strict_json, validate_ledger
from spark import compare as portability, evidence
from storage import DESIGN, OUT, ROOT, TOKEN, checkpoint, read_checkpoint


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT, text=True)


def leaves(value, prefix=()):
    if isinstance(value, dict) and value:
        for key, child in value.items():
            yield from leaves(child, (*prefix, key))
    elif isinstance(value, list) and value:
        for key, child in enumerate(value):
            yield from leaves(child, (*prefix, key))
    else:
        yield prefix


@pytest.fixture(scope="module")
def headline():
    calculated = analyze()
    expected = construct(calculated)
    archived = strict_json((ROOT/"wave24_handoff.json").read_bytes())
    compare(archived, expected)
    return archived, expected, calculated


def test_every_handoff_leaf_mutation(headline):
    archived, expected, _ = headline
    paths = tuple(leaves(archived))
    assert len(paths) >= 65
    for path in paths:
        changed = deepcopy(archived)
        node = changed
        for part in path[:-1]:
            node = node[part]
        node[path[-1]] = {"changed_by_test": True}
        with pytest.raises(AssertionError):
            compare(changed, expected)


def test_deterministic_replay_and_production_blocking(headline):
    calculated, _ = check()
    assert calculated == headline[2]
    assert calculated["radial_ward_scope"].startswith("radial-sector check only")
    for row in calculated["starts"].values():
        if row["n_post"]:
            assert row["B"] == max(50, int(np.ceil(20*max(row["tau_int"].values()))))
            assert row["K_blocks"] == row["n_post"]//row["B"]
            assert {"phase_real", "phase_imag", *OBS} <= row["tau_int"].keys()


@pytest.fixture(scope="module")
def fixed():
    archive = strict_json((OUT/"archive_24o_kernel.json").read_bytes())
    mac = strict_json((OUT/"mac_replay.json").read_bytes())
    assert archive["dimension"] == mac["dimension"] == 384
    assert len(archive["cases"]) == len(mac["cases"]) == 5
    assert grade(archive) == grade(mac) == "PASS"
    return archive, mac


@pytest.mark.parametrize("field", FIELDS)
def test_independent_kernel_grade_mutation(fixed, field):
    mutant = deepcopy(fixed[1])
    mutant["cases"][0][field] = 2*DESIGN["kernel"][FIELDS[field]]
    assert grade(mutant) == "FAIL"


@pytest.mark.parametrize("field", ["action", "phase", "gradient", "config", "determinant_unit_phase"])
def test_portability_live_mutations(fixed, field):
    archive, mac = fixed
    assert portability(mac, archive, mac)["passed"]
    mutant = deepcopy(mac)
    row = mutant["cases"][0]
    if field == "action":
        row[field] += 1e-6
    elif field in ("gradient", "config"):
        row[field][0][0] += .01
    else:
        row[field] = [-value for value in row[field]]
    assert not portability(mutant, archive, mac)["passed"]


def test_weyl_basis_and_phase_control(fixed):
    basis = generators(5)
    assert basis.shape == (24, 5, 5)
    assert np.max(np.abs(np.einsum("aij,bji->ab", basis, basis)-np.eye(24))) <= 1e-12
    assert np.max(np.abs(np.trace(basis, axis1=1, axis2=2))) <= 1e-12
    assert np.array_equal(weyl(), gamma_matrices())
    assert fixed[1]["missing_gamma_phase_residual"] > .01
    assert DESIGN["model"]["ward_target_4SB"] == 18*DESIGN["model"]["d"] == 432


def test_synthetic_full_observable_fit_and_variance():
    rng = np.random.default_rng(52)
    n = 2400
    phase = np.exp(.65j * rng.standard_normal(n))
    values = np.abs(rng.normal(2, .1, (n, len(OBS))))
    values[:, 0] += 106
    trace = np.zeros((n, 9))
    trace[:, 0], trace[:, 2], trace[:, -1] = 11, 1, .2
    _, tau, size = block_rule(phase, values)
    assert size == max(50, int(np.ceil(20*tau)))
    result = summary(estimate(phase, values, size), .5)
    assert np.isclose(result["sigma_max"]**2 + abs(complex(*result["phase"]))**2, 1.)
    assert np.isclose(result["SD_meas"]**2*(result["n"]-1)/result["n"], result["sigma_max"]**2)
    assert result["SNR_meas"] >= CONF["measured_snr_pass"]
    metadata = dict(meta=dict(status="complete", elapsed_before_archive_cpu_s=220.),
                    archive="test", sha256="test")
    row = diagnose([metadata]*3, (phase, values, trace), np.quantile(values[:, 1], [.95, .99]))
    assert row["blocks_grade"] == row["phase_grade"] == "PASS"
    assert row["doubled_block"]["same_prefix"]
    fit = scaling({"spread":row, "near-commuting":row}, {"phase_modulus":0.})
    assert [a["N"] for a in fit["anchors"]] == [3, 4, 5]
    assert set(fit["models"]) == {"F1", "F2", "F3"}
    assert all(set(model["costs"]) == {"5", "6", "8"} for model in fit["models"].values())
    assert fit["empirical_crossover_N"] is None


def test_lossless_archive_and_tracked_transport(capsys):
    path = ROOT/"transport_test.npz"
    arrays = {"data": np.frombuffer(bytes(range(255)) + TOKEN + bytes(range(255)), dtype=np.uint8)}
    try:
        digest = checkpoint(path, **arrays)
        assert np.array_equal(read_checkpoint(path)["data"], arrays["data"])
        assert TOKEN not in path.read_bytes().lower()
        with ZipFile(path) as zipped:
            assert all(TOKEN not in zipped.read(name).lower() for name in zipped.namelist())
        name = "spread_0.npz"
        evidence(name, path.read_bytes())
        print("LEDGER " + json.dumps(dict(stage="chain", exp_run_id="synthetic",
              start="spread", chunk=0, sha256=digest)))
        log = capsys.readouterr().out
        _, payloads = recover(log, "synthetic")
        assert payloads[name] == path.read_bytes()
        with pytest.raises(ValueError):
            recover(log.replace(digest, "9" * 64, 1), "synthetic")
    finally:
        path.unlink(missing_ok=True)


def test_caps_freeze_git_scope_and_sources():
    assert set(validate_ledger()) == {"task0", "analysis", *DESIGN["starts"]}
    top = Path(git("rev-parse", "--show-toplevel").strip())
    assert ROOT.is_relative_to(top)
    provenance = strict_json((ROOT/"provenance.json").read_bytes())
    base, freeze = provenance["base"], provenance["freeze"]
    assert git("rev-parse", freeze+"^").strip() == base
    assert subprocess.run(["git", "merge-base", "--is-ancestor", "c3c4dca", "HEAD"], cwd=ROOT).returncode == 1
    folder = ROOT.relative_to(top)
    for filename in ("design_gate.json", "verdict.py", "test_verdict.py"):
        assert git("show", f"{freeze}:{folder/filename}").encode() == (ROOT/filename).read_bytes()
    assert all((top/name).is_relative_to(ROOT) for name in
               git("diff", "--name-only", f"{base}..HEAD").splitlines())
    assert TOKEN not in git("log", "--format=%B", f"{base}..HEAD").encode().lower()
    external = "6a991340923ad489606612383e025f98d1fc97e7:exploratory/wave24_track24o_ikkt_su5_readiness_pilot/results/kernel.json"
    assert git("show", external).encode() == (OUT/"archive_24o_kernel.json").read_bytes()
    audit = "309b2bb485d7ed4c1a0c0b34bf52ac31015986d7:exploratory/wave24_audit_x24i_ikkt_unpolarized_reweighting_preflight/wave24_handoff.json"
    audit_rows = strict_json(git("show", audit))
    borrowed = strict_json((OUT/"audited_inputs.json").read_bytes())
    assert borrowed["su3_sign"] == audit_rows["su3_sign"]
    assert borrowed["su4_phase"] == audit_rows["su4_phase"]


def test_tables(headline):
    for stem in ("decisions", "findings", "sources"):
        rows = list(csv.DictReader((ROOT/(stem+".tsv")).read_text().splitlines(), delimiter="\t"))
        assert rows and len(rows) == len({row["id"] for row in rows})
        assert len(rows) == len({tuple(row.values()) for row in rows})
        if stem == "findings":
            assert {row["id"]:row["severity"] for row in rows} == headline[0]["severity_by_finding"]
        if stem == "sources":
            for row in rows:
                assert row["alphaXiv"] == f"https://www.alphaxiv.org/abs/{row['id']}"
                assert row["verified_use"].startswith(("v1 ", "v2 "))


def test_strict_json_contamination_is_rejected():
    for invalid in ('{"x":NaN}', '{"x": Infinity}', '{"x":1e999}', '{"x":1,"x":2}'):
        with pytest.raises(ValueError):
            strict_json(invalid)


def test_file_hygiene():
    from PIL import Image
    import zlib

    refs = bytes([109, 115, 103, 95])
    for path in ROOT.rglob("*"):
        name = str(path.relative_to(ROOT)).encode()
        assert TOKEN not in name.lower() and refs not in name.lower()
        if not path.is_file() or path.suffix == ".pyc":
            continue
        raw = path.read_bytes()
        assert TOKEN not in raw.lower() and refs not in raw.lower(), path
        if path.suffix == ".npz":
            with ZipFile(path) as archive:
                for member in archive.namelist():
                    assert TOKEN not in member.encode().lower()
                    assert TOKEN not in archive.read(member).lower()
        elif path.suffix == ".pdf":
            for stream in re.findall(rb"stream\r?\n(.*?)\r?\nendstream", raw, flags=re.S):
                try:
                    inflated = zlib.decompress(stream)
                except zlib.error:
                    inflated = stream
                assert TOKEN not in inflated.lower(), path
        elif path.suffix == ".png":
            with Image.open(path) as image:
                assert TOKEN not in image.tobytes().lower()
        else:
            raw.decode("utf-8")
            assert not re.search(rb"[\x00-\x08\x0b-\x1f\x7f]", raw), path
        if path.suffix == ".json":
            strict_json(raw)
        if path.suffix == ".jsonl":
            for line in raw.splitlines():
                strict_json(line)


def test_arials_and_dpi():
    from PIL import Image

    figures = ROOT/"figures"
    assert "$" not in (figures/"draw.py").read_text()
    pngs = sorted(figures.glob("*.png"))
    assert len(pngs) == 2
    for png in pngs:
        with Image.open(png) as image:
            assert all(abs(v-300) < .01 for v in image.info["dpi"])
        result = subprocess.check_output(["/opt/homebrew/bin/pdffonts", png.with_suffix(".pdf")], text=True)
        fonts = [line.split()[0].split("+")[-1] for line in result.splitlines()[2:]]
        assert fonts and set(fonts) <= {"ArialMT", "Arial-BoldMT"}


@pytest.mark.parametrize("load,mem_kb,expected", [(16., 1_000_000, True),
                                                  (16.001, 1_000_000, False),
                                                  (15.999, 900_000, False)])
def test_spark_admission_thresholds(monkeypatch, load, mem_kb, expected):
    import spark

    monkeypatch.setattr(spark.os, "getloadavg", lambda: (load, 0, 0))
    monkeypatch.setattr(spark.Path, "read_text", lambda _: f"MemAvailable: {mem_kb} kB\n")
    sample = spark.admission()
    assert sample["admitted"] is expected
    assert sample["load1"] == load
    assert sample["mem_avail_gb"] == mem_kb*1024/1e9


def test_linux_corrects_rss_units(monkeypatch):
    from types import SimpleNamespace

    import spark

    monkeypatch.setattr(spark.resource, "getrusage", lambda _: SimpleNamespace(ru_maxrss=2048))
    monkeypatch.setattr(spark.sys, "platform", "linux")
    assert spark.meter(spark.time.monotonic())["peak_rss_mb"] == 2048*1024/1e6


def test_resume_preserves_position_rng_and_step(monkeypatch):
    from types import SimpleNamespace

    import sampler

    path = ROOT/"resume_test.npz"
    monkeypatch.setattr(sampler, "location", lambda *_: path)
    position = np.arange(240).reshape(10, 24) / 240
    rng = np.random.default_rng(240501)
    rng.random(123)
    meta = dict(start="spread", chunk=0, status="complete", h=.03, rng=rng.bit_generator.state,
                cumulative_sweeps=600)
    try:
        digest = checkpoint(path, final_position=position, metadata=np.array(json.dumps(meta)))
        replay, replay_rng, step, count = sampler.initial_state("spread", 1, SimpleNamespace(d=24), digest)
        assert np.array_equal(replay, position)
        assert np.array_equal(replay_rng.random(10), rng.random(10))
        assert step == .03 and count == 600
        with pytest.raises(ValueError, match="checkpoint hash"):
            sampler.initial_state("spread", 1, SimpleNamespace(d=24), "0"*64)
        with pytest.raises(ValueError, match="same start"):
            sampler.initial_state("near-commuting", 1, SimpleNamespace(d=24), digest)
    finally:
        path.unlink(missing_ok=True)


def test_series_archives_resumable_chunk_then_stops_on_block(monkeypatch, capsys):
    from hashlib import sha256

    import spark

    caps = []
    events = iter([dict(admitted=True, load1=1., mem_avail_gb=5.),
                   dict(admitted=False, load1=20., mem_avail_gb=5.)])
    run_id = "synthetic"
    payload = b"Warm-up checkpoint"
    digest = sha256(payload).hexdigest()

    def sample(config, row, cpu_base, prefix):
        assert config["chunk"] == 0 and cpu_base == 0. and prefix == "c0_"
        evidence("spread_0.npz", payload)
        row["sha256"] = digest
        return "complete"

    monkeypatch.setattr(spark, "identity", lambda: dict(exp_run_id=run_id))
    monkeypatch.setattr(spark, "check_identity", lambda _: None)
    monkeypatch.setattr(spark, "admission", lambda: next(events))
    monkeypatch.setattr(spark, "run_chain", sample)
    monkeypatch.setattr(spark.resource, "setrlimit", lambda _, cap: caps.append(cap))
    spark.chain_series(dict(start="spread", chunks=[0, 1, 2]), spark.time.monotonic())
    rows, restored = recover(capsys.readouterr().out, run_id)
    assert caps == [(3060, 3060)]
    assert [r["status"] for r in rows] == ["complete", "resource-blocked"]
    assert restored == {"spread_0.npz": payload}
