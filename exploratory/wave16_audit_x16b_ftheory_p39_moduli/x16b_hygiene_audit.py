"""Re-run Track 16B's own pytest, reproduce script and Lean from a clean clone of 8b739c2, then test mutations.

Usage: python3 x16b_hygiene_audit.py <scratch_dir>
The clone lives outside this folder. Results go to hygiene_audit_16b.json in this folder.
This script is not run by the test-suite (it takes several minutes); the tests check its frozen output.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
COMMIT = "8b739c2ef7e5b89cfa3e622a19634064a185147b"
FOLDER = "exploratory/wave16_track16b_ftheory_p39_moduli"
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
ENV = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2",
           TORCH_NUM_THREADS="4", ELAN_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1")

MUTATIONS = [
    ("M1 geometry JSON K3 18->19", "p39_geometry_16b.json", '"K3": 18,', '"K3": 19,'),
    ("M2 frozen benchmark delta3-delta2", "gauge_and_proton.json",
     '\n      "delta3_minus_delta2": 0.035646826279208454,', '\n      "delta3_minus_delta2": 0.535646826279208454,'),
    ("M3 frozen pion RPV bound", "gauge_and_proton.json",
     '"RPV_product_max_2TeV_for_unit_conversion": 3.5', '"RPV_product_max_2TeV_for_unit_conversion": 9.5'),
    ("M4 handoff tau_min 84->85", "moduli_handoff.json",
     '"tau_min_at_unit_stretch": "84"', '"tau_min_at_unit_stretch": "85"'),
    ("M5 wall certificate weight", "control.py", "    (4,0,0,0,0,0,0,0,2,1),\n    (4,0,0,0,0,0,0,6,2,1),",
     "    (5,0,0,0,0,0,0,0,2,1),\n    (4,0,0,0,0,0,0,6,2,1),"),
    ("M6 report headline number", "report.md", "τ_K ≥ 84 at unit stretch", "τ_K ≥ 48 at unit stretch"),
    ("M7 sources.tsv digest digit", "sources.tsv", "748f9fdfb9333bfb", "748f9fdfb9333bfc"),
    ("M8 central alpha_s", "phenomenology.py", "ALPHAS = (0.1171,0.1180,0.1189)", "ALPHAS = (0.1171,0.1181,0.1189)"),
    ("M9 SR ideal drop x1x3", "geometry.py", "(2,6),(2,5),(1,3),", "(2,6),(2,5),"),
]


def run(cmd, cwd, timeout=None):
    r = subprocess.run(cmd, cwd=cwd, env=ENV, capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def pytest_counts(text):
    tail = text.strip().splitlines()[-1] if text.strip() else ""
    counts = {k: 0 for k in ("passed", "failed", "skipped", "warnings", "errors", "error")}
    for n, k in re.findall(r"(\d+) (passed|failed|skipped|warnings?|errors?)", tail):
        k = {"warning": "warnings", "error": "errors"}.get(k, k)
        counts[k] = counts.get(k, 0) + int(n)
    return tail, counts


def main(scratch):
    scratch = Path(scratch)
    clone = scratch / "clone16b"
    common = subprocess.check_output(["git", "rev-parse", "--git-common-dir"], cwd=HERE, text=True).strip()
    common = str((HERE / common).resolve()) if not os.path.isabs(common) else common
    if not clone.exists():
        subprocess.check_call(["git", "clone", "--quiet", "--shared", "--no-checkout", common, str(clone)])
    subprocess.check_call(["git", "checkout", "--quiet", "--detach", COMMIT], cwd=clone)
    head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=clone, text=True).strip()
    assert head == COMMIT
    folder = clone / FOLDER
    out = dict(commit=COMMIT, clone_head=head)
    anc = subprocess.run(["git", "merge-base", "--is-ancestor", "c3c4dca", "HEAD"], cwd=clone).returncode
    out["quarantine_c3c4dca_is_ancestor_exit"] = anc
    out["base_35f67a9_is_ancestor_exit"] = subprocess.run(
        ["git", "merge-base", "--is-ancestor", "35f67a9beda43ede9f3e26620517ffbb4a975e1b", "HEAD"], cwd=clone).returncode
    # mirror comparison
    mirror = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave16-track16b-ftheory-p39-moduli-2026-12-03")
    rc, txt = run(["diff", "-r", str(folder), str(mirror)], cwd=clone)
    out["mirror_diff_exit"] = rc
    # pytest
    rc, txt = run([sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v"], cwd=folder)
    tail, counts = pytest_counts(txt)
    out["pytest"] = dict(exit=rc, summary=tail, counts=counts)
    # reproduce.py determinism
    rc, txt = run([sys.executable, "reproduce.py"], cwd=folder)
    st = subprocess.check_output(["git", "status", "--porcelain"], cwd=clone, text=True)
    out["reproduce"] = dict(exit=rc, git_status_after=st.strip().splitlines())
    # Lean compile
    rc, txt = run([LEAN, "-DwarningAsError=true", "Bookkeeping.lean"], cwd=folder)
    axioms = sorted(set(a.strip() for line in re.findall(r"depends on axioms: \[(.*?)\]", txt) for a in line.split(",")))
    out["lean"] = dict(exit=rc, warnings=txt.count("warning:"), errors=txt.count("error:"),
                       theorems=len(re.findall(r"^theorem ", (folder / "Bookkeeping.lean").read_text(), re.M)),
                       axioms_union=axioms,
                       sorry=len(re.findall(r"\bsorry\b", (folder / "Bookkeeping.lean").read_text())),
                       version=subprocess.check_output([LEAN, "--version"], text=True).strip())
    rc, txt = run([sys.executable, "lean_audit.py"], cwd=folder)
    st = subprocess.check_output(["git", "status", "--porcelain"], cwd=clone, text=True)
    out["lean_audit_rerun"] = dict(exit=rc, git_status_after=st.strip().splitlines())
    # restore any regenerated files byte-for-byte from the commit
    for rel in st.strip().splitlines():
        path = rel[3:]
        blob = subprocess.check_output(["git", "show", f"{COMMIT}:{path}"], cwd=clone)
        (clone / path).write_bytes(blob)
    # mutations
    muts = []
    for label, fname, old, new in MUTATIONS:
        p = folder / fname
        orig = p.read_bytes()
        text = orig.decode()
        assert text.count(old) == 1, (label, text.count(old))
        p.write_text(text.replace(old, new, 1))
        rc, txt = run([sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-x", "-q"], cwd=folder)
        tail, counts = pytest_counts(txt)
        failing = re.findall(r"FAILED (\S+)", txt)
        muts.append(dict(mutation=label, file=fname, pytest_exit=rc, caught=rc != 0, summary=tail,
                         first_failing=failing[:1]))
        p.write_bytes(orig)
        assert hashlib.sha256(p.read_bytes()).hexdigest() == hashlib.sha256(orig).hexdigest()
    out["mutations"] = muts
    st = subprocess.check_output(["git", "status", "--porcelain"], cwd=clone, text=True)
    out["clone_clean_after_mutations"] = st.strip() == ""
    (HERE / "hygiene_audit_16b.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")
    print(json.dumps(out, indent=1)[:4000])


if __name__ == "__main__":
    main(sys.argv[1])
