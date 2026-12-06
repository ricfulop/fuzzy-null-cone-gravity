"""Audit X24F probe E: replay Track 24F at 7df2ba5 in a throwaway copy and check its hygiene.

Runs 24F's own documented sequence (freeze_terms, reproduce stage1, lean_replay, plot, pytest) in
a fresh `git archive` copy under the session scratchpad (never in this folder), then compares every
regenerated file with the committed bytes.  Also: gate-versus-final diff for the frozen files,
file count, mirror diff, banned-token scan, figure fonts, controls and the CPU used.

Usage: python3 -B guard.py replay_24f.py <scratch_dir>
"""
import hashlib
import json
import os
import re
import subprocess
import sys
import time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
TOP = subprocess.check_output(["git", "rev-parse", "--show-toplevel"], cwd=HERE, text=True).strip()
GATE = "551730e33abf0c7ef3f49911d7d28cd1e6227e14"
FINAL = "7df2ba5e19d6269094c4640f5d684c9d8b9f28ab"
SUB = "exploratory/wave24_track24f_z4r_witness_f_and_d_flat_solve"
MIRROR = ("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
          "wave24-track24f-z4r-witness-f-and-d-flat-solve-2026-12-04")
FROZEN = ["design_gate.json", "superpotential_terms.tsv", "verdict.py", "solver.py", "controls.py",
          "algebra.py", "model.py", "freeze_terms.py"]
TOKEN = (chr(111) + chr(114) + chr(120)).encode()
ENV = {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
       "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}


def sh(cmd, cwd, env=None):
    t0 = time.time()
    r0 = os.times()
    p = subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True)
    r1 = os.times()
    cpu = (r1.children_user - r0.children_user) + (r1.children_system - r0.children_system)
    return p.returncode, p.stdout, p.stderr, time.time() - t0, cpu


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        h.update(fh.read())
    return h.hexdigest()


def committed_bytes(commit, rel):
    return subprocess.run(["git", "show", "%s:%s/%s" % (commit, SUB, rel)], cwd=TOP,
                          capture_output=True).stdout


def main(scratch):
    out = {"gate": GATE, "final": FINAL}
    # gate vs final
    gate_files = subprocess.check_output(["git", "ls-tree", "-r", "--name-only", GATE, "--", SUB],
                                         cwd=TOP, text=True).split()
    final_files = subprocess.check_output(["git", "ls-tree", "-r", "--name-only", FINAL, "--", SUB],
                                          cwd=TOP, text=True).split()
    out["n_files_final"] = len(final_files)
    out["frozen_unchanged"] = {f: committed_bytes(GATE, f) == committed_bytes(FINAL, f) for f in FROZEN}
    res_at_gate = [f for f in gate_files if any(k in f for k in ("results.json", "solutions/", "handoff",
                                                                   "lean_status", "figures/constraint"))]
    out["result_files_at_gate"] = res_at_gate
    times = {}
    for c in (GATE, FINAL):
        times[c] = subprocess.check_output(["git", "log", "-1", "--format=%cI", c], cwd=TOP, text=True).strip()
    out["commit_times"] = times
    # two fresh copies: "run" is replayed, "pristine" stays as committed (mirror diff, figure checks)
    arch = subprocess.run(["git", "archive", FINAL, "--", SUB], cwd=TOP, capture_output=True).stdout
    for sub in ("run", "pristine"):
        os.makedirs(os.path.join(scratch, sub), exist_ok=False)
        p = subprocess.run(["tar", "-x", "-C", os.path.join(scratch, sub)], input=arch, capture_output=True)
        assert p.returncode == 0
    work = os.path.join(scratch, "run", SUB)
    pristine = os.path.join(scratch, "pristine", SUB)
    env = dict(os.environ)
    env.update(ENV)
    env["MPLCONFIGDIR"] = os.path.join(scratch, ".mpl")
    steps = [["freeze_terms.py"], ["reproduce.py", "stage1"], ["lean_replay.py"], ["figures/plot_counts.py"],
             ["-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v"]]
    logs = {}
    cpu_total = 0.0
    for st in steps:
        rc, so, se, wall, cpu = sh([sys.executable, "-B"] + st, work, env)
        cpu_total += cpu
        key = " ".join(st)
        txt = re.sub(r"in [0-9.]+s", "in <t>s", so + se)
        logs[key] = {"rc": rc, "wall_s": round(wall, 1), "cpu_s": round(cpu, 1), "tail": txt[-1500:]}
    out["steps"] = logs
    out["replay_cpu_s"] = round(cpu_total, 1)
    pt = logs["-m pytest -p no:cacheprovider -W error -v"]["tail"]
    m = re.search(r"(\d+) passed", pt)
    out["pytest_passed"] = int(m.group(1)) if m else 0
    out["pytest_failed"] = int(re.search(r"(\d+) failed", pt).group(1)) if re.search(r"(\d+) failed", pt) else 0
    out["pytest_skipped"] = int(re.search(r"(\d+) skipped", pt).group(1)) if re.search(r"(\d+) skipped", pt) else 0
    out["pytest_warnings"] = int(re.search(r"(\d+) warning", pt).group(1)) if re.search(r"(\d+) warning", pt) else 0
    # regenerated files vs committed bytes
    diffs = []
    for f in final_files:
        rel = f[len(SUB) + 1:]
        path = os.path.join(work, rel)
        if not os.path.exists(path):
            diffs.append((rel, "missing"))
            continue
        with open(path, "rb") as fh:
            b = fh.read()
        if b != committed_bytes(FINAL, rel):
            diffs.append((rel, "changed"))
    out["regenerated_differs"] = diffs
    extra = []
    for root, dirs, files in os.walk(work):
        for fn in files:
            rel = os.path.relpath(os.path.join(root, fn), work)
            if "%s/%s" % (SUB, rel) not in final_files and not rel.startswith(".mpl") and \
                    "__pycache__" not in rel:
                extra.append(rel)
    out["regenerated_extra_files"] = sorted(extra)
    # lean status
    st = json.loads(committed_bytes(FINAL, "solutions/lean_status.json"))
    out["lean_status_committed"] = {k: st[k] for k in st if not isinstance(st[k], (list, dict))}
    out["lean_mutations_committed"] = st.get("mutations", {})
    with open(os.path.join(work, "solutions", "lean_status.json"), encoding="utf-8") as fh:
        st2 = json.load(fh)
    out["lean_mutations_replayed"] = st2.get("mutations", {})
    out["lean_axioms_replayed"] = st2.get("axioms", [])
    lean_src = committed_bytes(FINAL, "Checks.lean").decode()
    out["lean_theorems"] = len(re.findall(r"^theorem ", lean_src, re.M))
    out["lean_has_sorry"] = "sorry" in re.sub(r"/-.*?-/|--[^\n]*", "", lean_src, flags=re.S)
    out["lean_native_decide"] = "native_decide" in lean_src
    # mirror
    rc, so, se, _, _ = sh(["diff", "-r", pristine, MIRROR], scratch)
    out["mirror_diff_rc"] = rc
    out["mirror_diff_lines"] = len((so + se).splitlines())
    # banned token in committed files
    hits = []
    for f in final_files:
        rel = f[len(SUB) + 1:]
        if TOKEN in committed_bytes(FINAL, rel).lower() or TOKEN.decode() in f.lower():
            hits.append(rel)
    out["banned_token_hits"] = hits
    # figure fonts
    pdf = os.path.join(pristine, "figures", "constraint_counts.pdf")
    rc, so, se, _, _ = sh(["/opt/homebrew/bin/pdffonts", pdf], scratch)
    fonts = sorted({ln.split()[0].split("+")[-1] for ln in so.splitlines()[2:] if ln.strip()})
    out["figure_fonts"] = fonts
    out["figure_dpi_png"] = None
    try:
        from PIL import Image
        with Image.open(os.path.join(pristine, "figures", "constraint_counts.png")) as im:
            out["figure_dpi_png"] = [round(float(x)) for x in im.info.get("dpi", (0, 0))]
    except ImportError:
        pass
    # controls
    res = json.loads(committed_bytes(FINAL, "results.json"))
    out["controls"] = res["controls"]
    out["verdict_24F"] = res["verdict"]
    return out


if __name__ == "__main__":
    scratch = sys.argv[1]
    r = main(scratch)
    os.makedirs(os.path.join(HERE, "outputs"), exist_ok=True)
    with open(os.path.join(HERE, "outputs", "replay_24f.json"), "w", encoding="utf-8") as fh:
        json.dump(r, fh, indent=1, allow_nan=False, default=str)
    print(json.dumps({k: v for k, v in r.items() if k not in ("steps", "controls")}, indent=1, default=str))
    for k, v in r["steps"].items():
        print(k, v["rc"], v["wall_s"], v["cpu_s"])
