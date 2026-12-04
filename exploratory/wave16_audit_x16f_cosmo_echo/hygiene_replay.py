"""X16F probe 5: replay 16F's pytest and Lean from a clean `git archive` of 39e51fa, then mutate inputs.

The audited code runs only inside a temporary extraction; nothing from it is imported here.
Each mutation edits one committed result/input file and reruns the tests that should guard it.
A mutation that leaves the tests green is recorded as SURVIVED (a coverage gap).
"""
import json
import os
import re
import subprocess
import tempfile
from pathlib import Path

from audit_common import DOWNLOADS, HERE, save

REPO = HERE.parents[1]
COMMIT = "39e51fae62d53faf9dab2fea2c41ace140b1a04e"
FOLDER = "exploratory/wave16_track16f_cosmo_echo_robustness"
LEAN = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
UV = ["uv", "run", "--isolated", "--no-project", "--python", "3.12", "--with", "numpy==2.5.5",
      "--with", "scipy==1.18.1", "--with", "camb==2.0.5", "--with", "h5py==3.16.0", "--with",
      "matplotlib==3.11.2", "--with", "pytest==9.2.0", "--with", "pillow"]
ENV = {**os.environ, "OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
       "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1",
       "W16F_INPUTS": str(DOWNLOADS)}


def extract(dest):
    archive = subprocess.run(["git", "-C", str(REPO), "archive", COMMIT, "--", FOLDER],
                             capture_output=True, check=True).stdout
    subprocess.run(["tar", "-x", "-C", str(dest)], input=archive, check=True)
    return Path(dest) / FOLDER


def pytest(folder, select=None):
    cmd = UV + ["pytest", "-p", "no:cacheprovider", "-W", "error", "-q", "-rA"]
    if select:
        cmd += ["-k", select]
    res = subprocess.run(cmd, cwd=folder, env=ENV, capture_output=True, text=True)
    tail = res.stdout.strip().splitlines()[-1] if res.stdout.strip() else res.stderr[-300:]
    counts = {k: int(v) for v, k in re.findall(r"(\d+) (passed|failed|skipped|warnings?|errors?)", tail)}
    return {"exit": res.returncode, "summary": tail, "counts": counts}


def edit_json(path, fn):
    data = json.loads(path.read_text())
    fn(data)
    path.write_text(json.dumps(data, indent=2) + "\n")


def mutations():
    def q_shift(d):
        g = next(g for g in d["grid"] if g["sn"] == "DES-SN5YR")
        g["q"] = 12.50
    def cpl_chi2(d):
        g = next(g for g in d["grid"] if g["sn"] == "Pantheon+")
        g["CPL"]["chi2"] += 0.5
    def on_stat(d):
        d["events"]["GW150914"]["on_stat"] = 30.0
    def ungated(d):
        d["events"]["GW150914"]["on_stat_ungated"] = 31.0
    def label(d):
        d[3]["label"] = "derived"
    def manifest_hash(d):
        d["desi_dr2_bao_mean"]["sha256"] = "0" * 64
    def injections(d):
        d["events"]["GW190519_153544"]["efficiencies"][1]["on_recovered"] = 72
    return [
        ("cosmology_results.json", q_shift, "cmb_grid", "DES Q 12.843 -> 12.50"),
        ("cosmology_results.json", cpl_chi2, "cmb_grid", "Pantheon+ CPL chi2 +0.5 (breaks Q bookkeeping)"),
        ("echo_results.json", on_stat, "echo_bank", "GW150914 gated on-statistic 30.96 -> 30.0"),
        ("echo_results.json", ungated, "echo_bank", "GW150914 ungated on-statistic 16.32 -> 31.0"),
        ("falsifier_dossier_v1.json", label, "dossier", "echo-GW150914 label phenomenological -> derived"),
        ("data_manifest.json", manifest_hash, "hygiene", "DESI DR2 BAO mean sha256 -> zeros (valid hex)"),
        ("echo_results.json", injections, "echo_bank or injection", "GW190519 SNR-5 recoveries 59 -> 72 (fraction left stale)"),
    ]


def lean(folder):
    src = (folder / "Counting.lean").read_text()
    base = subprocess.run([str(LEAN), str(folder / "Counting.lean")], capture_output=True, text=True, env=ENV)
    out = {"exit": base.returncode, "warnings": (base.stdout + base.stderr).count("warning:"),
           "axioms": sorted({a.strip() for m in re.findall(r"axioms: \[(.*?)\]", base.stdout) for a in m.split(",")}),
           "theorems": src.count("\ntheorem "), "mutations": []}
    extra = [("k ≤ 203", "k ≤ 204", "16F mutation 1"),
             ("20 * (k + 1) ≤ 4097", "20 * (k + 1) ≤ 4096", "audit: drop the +1 in the slide denominator"),
             ("20 * (k + 1) ≤ 4097", "20 * (k + 1) ≤ 4099", "audit: denominator 4099"),
             ("(3 : Nat) * 73 < 11 * 73", "(11 : Nat) * 73 < 3 * 73", "16F mutation 2"),
             ("= restricted - free := by omega", "= free - restricted := by omega", "16F mutation 3")]
    with tempfile.TemporaryDirectory() as tmp:
        for before, after, note in extra:
            p = Path(tmp) / "M.lean"
            p.write_text(src.replace(before, after))
            r = subprocess.run([str(LEAN), str(p)], capture_output=True, text=True, env=ENV)
            out["mutations"].append({"before": before, "after": after, "note": note, "exit": r.returncode,
                                     "killed": r.returncode != 0})
    return out


def main():
    result = {"commit": COMMIT}
    with tempfile.TemporaryDirectory() as tmp:
        folder = extract(tmp)
        result["clean_pytest"] = pytest(folder)
        print("clean", result["clean_pytest"], flush=True)
        result["lean"] = lean(folder)
        print("lean", result["lean"], flush=True)
        rows = []
        for fname, fn, select, note in mutations():
            path = folder / fname
            original = path.read_bytes()
            target = json.loads(original)
            fn(target)
            edit_json(path, fn)
            res = pytest(folder, select)
            path.write_bytes(original)
            rows.append({"file": fname, "mutation": note, "tests": select, "exit": res["exit"],
                         "summary": res["summary"], "killed": res["exit"] != 0})
            print(rows[-1], flush=True)
        result["input_mutations"] = rows
    save("hygiene_replay_results.json", result)


if __name__ == "__main__":
    main()
