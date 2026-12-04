import csv
import json
from pathlib import Path
import re
import subprocess

import numpy as np
import pytest

from calibration import metric_distance, polygons
from common import HERE, sha
from echoes import Filter, FS, load, p_rank, remnant_template, template_wave


def read(name):
    return json.loads((HERE/name).read_text())


@pytest.fixture(scope="session", autouse=True)
def cleanup_local_bytecode():
    yield
    for path in HERE.rglob("*.pyc"):
        path.unlink()
    for path in sorted(HERE.rglob("__pycache__"),key=lambda p:len(p.parts),reverse=True):
        path.rmdir()


def test_hygiene():
    banned = re.compile("".join(chr(k) for k in (111,114,120)),re.IGNORECASE)
    files = [p for p in HERE.rglob("*") if p.is_file() and ".inputs" not in p.parts and "__pycache__" not in p.parts]
    assert not any(banned.search(p.relative_to(HERE).as_posix()) for p in files)
    for p in files:
        if p.suffix in {".py",".md",".lean",".tsv",".json",".csv"}:
            assert not banned.search(p.read_text()), p.name
        if p.suffix == ".json":
            def fail_constant(value):
                raise ValueError(value)
            json.loads(p.read_text(),parse_constant=fail_constant)
    with (HERE/"decisions.tsv").open() as handle:
        rows = list(csv.DictReader(handle,delimiter="\t"))
    assert len(rows) == len({tuple(x.values()) for x in rows}) == len({x["id"] for x in rows})
    assert len(rows) >= 20
    log = (HERE/"report.md").read_text()
    assert log.splitlines()[-1]
    assert log.rsplit("\n## ",1)[1].startswith("Honest Open Limits\n")
    assert all(word in log for word in ("MAJOR","MINOR","VERIFIED_PASS","OPEN","Certified","Numerical"))
    for name,val in read("data_manifest.json").items():
        assert val["url"].startswith("https://") and re.fullmatch("[a-f0-9]{64}",val["sha256"]),name
    assert sha(HERE/"historical/GW190519_template.csv") == "331692e3d7e6462d294b6ddc47c0bcf062cb853e074bda4ae5c935fe0424b0c0"


def test_figure_fonts_and_pair():
    from PIL import Image
    png = HERE/"figures/echo_recovery.png"
    with Image.open(png) as img:
        assert img.width >= 1800 and img.info["dpi"][0] == pytest.approx(300.,abs=.01)
    pdf = png.with_suffix(".pdf")
    lines = subprocess.check_output(["/opt/homebrew/bin/pdffonts",str(pdf)],text=True).splitlines()[2:]
    fonts = {r.split()[0].split("+")[-1] for r in lines}
    assert fonts and fonts <= {"ArialMT","Arial-BoldMT"}


def test_planck_reference():
    from cosmo import Planck
    assert Planck().reference() == pytest.approx([-291.334812354180,-101.581230687226,-293.955865017951],abs=1e-9)


def assert_legacy(row):
    assert row["trials"] == 72
    assert row["exceedances"] == (10 if row["psd_pieces"]=="gate14" else 2)
    assert row["p_rank"] == (row["exceedances"]+1)/73


def test_replayed_historical_ranks_and_mutation():
    rows = read("echo_results.json")["historical_factorial"]
    assert len(rows) == 16
    a = next(x for x in rows if x["psd_pieces"]=="audit" and x["segment_s"]==4 and x["tukey_alpha"]==.1)
    b = next(x for x in rows if x["psd_pieces"]=="gate14" and x["segment_s"]==2 and x["tukey_alpha"]==.08)
    for row in (a,b):
        assert_legacy(row)
    assert a["on"] == pytest.approx(18.66848207560,abs=1e-7)
    assert b["on"] == pytest.approx(14.28580042025,abs=1e-7)
    with pytest.raises(AssertionError):
        assert_legacy({**a,"exceedances":a["exceedances"]+1})


@pytest.mark.parametrize("name",["GW150914","GW190519_153544"])
def test_echo_bank_and_counts(name):
    v = read("echo_results.json")["events"][name]
    assert len(v["bank"]) == 18
    assert v["slide_rank"]["trials"] == 4096
    assert p_rank(np.asarray(v["background_trials"]),v["on_stat"]) == v["slide_rank"]
    anchors = {"GW150914":(12,30.9615657975),"GW190519_153544":(272,22.9161683928)}
    count,stat = anchors[name]
    assert v["slide_rank"]["exceedances"] == count
    assert v["on_stat"] == pytest.approx(stat,abs=1e-6)
    assert v["injections"] == 288
    assert all(x["n"]==72 and x["on_fraction"]==x["on_recovered"]/x["n"] for x in v["efficiencies"])
    assert min(v["slide_p_leave_1sec_block_range"]) <= v["slide_rank"]["p_rank"] <= max(v["slide_p_leave_1sec_block_range"])


def test_injection_linearity():
    _, xs, merger = load("GW150914")
    n = xs.shape[1]
    spec = remnant_template(63.1,.09,.69,0.)
    pulse = template_wave(spec,n).real * 1e-21
    bank = Filter(xs,merger,pulse[None,:],(70,500),gate=True)
    position = round(merger + spec.delay*FS)
    injections = np.stack([np.roll(pulse,position), np.roll(pulse,position+20)])
    actual = bank.apply((xs+injections)*bank.taper*bank.gate) - bank.z
    pure = bank.apply(np.stack([pulse,pulse]))
    pred = np.stack([np.roll(pure[0],position),np.roll(pure[1],position+20)])
    assert np.max(abs(actual-pred)) < 2e-10


def test_cmb_grid():
    r = read("cosmology_results.json")
    assert len(r["grid"]) == 16
    for g in r["grid"]:
        assert g["q"] == pytest.approx(g["nonphantom"]["chi2"]-g["CPL"]["chi2"],abs=1e-10)
        assert g["q"] >= 0.
        assert g["diagnostics_local_iid"]["rank_folded_split_rhat_max"] < 1.01
        assert min(g["diagnostics_local_iid"]["bulk_ess"]) > 4200
        assert all(v["simulations"]==50000 for v in g["simulation"]["null_scenarios"].values())
    assert all(len(f)==5 for f in r["base"].values())
    for sn,q in [("DES-SN5YR",12.84319),("Pantheon+",7.19659)]:
        assert next(g for g in r["grid"] if g["sn"]==sn)["q"] == pytest.approx(q,abs=.01)


def test_projection_on_known_boundary():
    polygon = polygons([(-2.,0.),(-1.5,1.)],True)
    assert metric_distance(np.array([[-1.5,.4],[-.8,-.4],[-.9,0.]]),polygon,np.eye(2)) == pytest.approx([.25,.02,0.])


def test_json_dossier_and_lean():
    d = read("falsifier_dossier_v1.json")
    assert len(d) == 5 and len({r["id"] for r in d})==5
    assert all(r["label"]=="phenomenological" and "uncertainty" in r["current"] and r["threshold"] for r in d)
    proof = read("lean_results.json")
    assert (proof["theorems"],proof["warnings"],proof["sorry"]) == (5,0,0)
    assert len(proof["mutations"]) == 3
    assert all(m["exit"]==1 for m in proof["mutations"])
