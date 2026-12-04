"""Audit X19F task 6: rerun Track 19F's pytest and Lean from a clean archive of 5673431, mutate serialized
fields, and check the 19F mirror, control characters and the banned token. Writes hygiene_19f.json.

Run: python3 -I hygiene_19f.py   (needs uv for 19F's pinned camb/numpy/scipy/pytest; about 2 minutes)
"""
import json
import os
import re
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
REPO = Path(subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=ROOT, capture_output=True, text=True,
                           check=True).stdout.strip())
TIP = "567343196e6643a46c98015ede4d27d5ce97ee2d"
DIR19F = "exploratory/wave19_track19f_dr3_bao_and_derived_falsifiers"
MIRROR19F = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
                 "wave19-track19f-dr3-bao-and-derived-falsifiers-2026-12-03")
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
UV = ["uv", "run", "--isolated", "--no-project", "--with", "camb==2.0.5", "--with", "numpy==2.3.4",
      "--with", "scipy==1.16.2", "--with", "pytest==8.4.2", "python", "-m", "pytest", "-p", "no:cacheprovider",
      "-W", "error"]
BANNED = chr(111) + chr(114) + chr(120)
CASES = [
    ("prediction", "wave20_handoff.json", ["reference_DM_over_rd", "LCDM"], 1e-6),
    ("cutoff", "wave20_handoff.json", ["critical_local_two_sided_sigma"], -0.584693),
    ("forecast_probability", "wave20_handoff.json",
     ["conditional_central_forecast", "A", "LCDM", "headline", "NEITHER_REJECTED"], -1e-9),
    ("planck_sigma", "wave20_handoff.json", ["planck_sigma"], 0.001),
    ("freeze_reference_value", "dr3_preregistration.json", ["references", "LCDM", "DM_over_rd"], 1e-6),
]


def env():
    e = dict(os.environ)
    e.update({"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
              "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"})
    return e


def extract(dest):
    """Clean checkout of the 19F folder at the tip, placed at the same relative path inside a git repo copy
    (19F's history test uses git, so the archive is extracted into a fresh clone)."""
    subprocess.run(["git", "clone", "-q", "--no-checkout", str(REPO), str(dest)], check=True)
    subprocess.run(["git", "-C", str(dest), "checkout", "-q", TIP], check=True)
    return dest / DIR19F


def parse_pytest(out):
    summary = [ln for ln in out.splitlines() if re.search(r"\d+ (passed|failed)", ln)]
    line = summary[-1] if summary else ""
    get = lambda k: int(m.group(1)) if (m := re.search(rf"(\d+) {k}", line)) else 0
    return {"passed": get("passed"), "failed": get("failed"), "skipped": get("skipped"),
            "warnings": get("warning"), "summary": re.sub(r" in [0-9.]+s.*$", "", line.strip("= "))}


def mutate(folder, path, keys, delta):
    data = json.loads((folder / path).read_text())
    cur = data
    for k in keys[:-1]:
        cur = cur[k]
    cur[keys[-1]] = cur[keys[-1]] + delta
    (folder / path).write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def text_checks(folder):
    ctrl, banned = [], []
    for p in sorted(folder.rglob("*")):
        if p.is_dir() or "__pycache__" in p.parts or p.suffix in (".png", ".pdf", ".zip"):
            continue
        data = p.read_bytes()
        try:
            text = data.decode("utf-8")
        except UnicodeDecodeError:
            continue
        if re.search(r"[\x00-\x08\x0b\x0c\x0e-\x1f\x7f]", text):
            ctrl.append(p.name)
        if BANNED in text.lower() or BANNED in p.name.lower():
            banned.append(p.name)
    return ctrl, banned


def main():
    res = {"schema": "x19f_hygiene_19f_v1", "tip": TIP}
    with tempfile.TemporaryDirectory() as tmp:
        folder = extract(Path(tmp) / "repo")
        res["n_files"] = sum(1 for p in folder.rglob("*") if p.is_file())
        proc = subprocess.run(UV + ["-v"], cwd=folder, capture_output=True, text=True, env=env())
        res["pytest"] = parse_pytest(proc.stdout) | {"exit": proc.returncode}
        res["pytest"]["tests"] = [ln.split("::")[1].split(" ")[0] for ln in proc.stdout.splitlines()
                                  if "::" in ln and "PASSED" in ln]
        lean = subprocess.run([LEAN, "Freeze.lean"], cwd=folder, capture_output=True, text=True, env=env())
        lean_src = (folder / "Freeze.lean").read_text()
        res["lean"] = {"exit": lean.returncode, "stdout": lean.stdout.strip()[:2000], "stderr": lean.stderr.strip(),
                       "n_theorems": len(re.findall(r"^\s*theorem\s", lean_src, re.M)),
                       "sorry": "sorry" in lean_src, "native_decide": "native_decide" in lean_src,
                       "imports": re.findall(r"^import\s+\S+", lean_src, re.M)}
        res["mutations"] = {}
        for label, path, keys, delta in CASES:
            original = (folder / path).read_bytes()
            try:
                mutate(folder, path, keys, delta)
                p = subprocess.run(UV + ["-q"], cwd=folder, capture_output=True, text=True, env=env())
                failed = [ln.split("::")[1].split(" ")[0] for ln in p.stdout.splitlines() if ln.startswith("FAILED")]
                res["mutations"][label] = {"file": path, "keys": keys, "delta": delta, "exit": p.returncode,
                                           "caught": p.returncode != 0 and bool(failed), "failed_tests": failed}
            finally:
                (folder / path).write_bytes(original)
        ctrl, banned = text_checks(folder)
        res["control_char_files"] = ctrl
        res["banned_token_files"] = banned
        if MIRROR19F.is_dir():
            d = subprocess.run(["diff", "-r", "-x", "__pycache__", str(folder), str(MIRROR19F)],
                               capture_output=True, text=True)
            res["mirror"] = {"path": str(MIRROR19F), "diff_r_exit": d.returncode, "diff_lines": d.stdout.count("\n")}
        else:
            res["mirror"] = {"path": str(MIRROR19F), "diff_r_exit": None, "note": "mirror missing"}
    (ROOT / "hygiene_19f.json").write_text(json.dumps(res, indent=1, allow_nan=False) + "\n")
    print(json.dumps({k: v for k, v in res.items() if k != "lean"}, indent=1))
    print("lean", {k: v for k, v in res["lean"].items() if k != "stdout"})


if __name__ == "__main__":
    main()
