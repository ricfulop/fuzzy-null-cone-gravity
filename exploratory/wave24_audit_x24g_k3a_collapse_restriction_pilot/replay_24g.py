"""Replay Track 24G's own verification commands at its frozen commit (no import of its code).

Usage: python -I replay_24g.py WORKDIR CACHE_DIR LEDGER
  WORKDIR   an empty scratch directory; the 24G folder is extracted there with
            `git archive` (read-only use of the commit, never merged);
  CACHE_DIR the 24G cache layout dkmmr/source.tar.gz, mmns/data.p, mmns-extra/data.p
            (byte hashes are checked by 24G's own reader);
  LEDGER    compute ledger to append to.
Writes outputs/replay_24g.json in this folder.

Each command is one light-load job: the 1-minute load is read in this process
before launch (wait while > 16), and the child runs under RLIMIT_CPU = 30
core-minutes with at most 2 BLAS threads.
"""

import hashlib
import io
import json
import re
import struct
import subprocess
import sys
import tarfile
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from jobguard import job  # noqa: E402
G24_COMMIT = "dc2a493068a5a5fa620db628c0fcafae6b7e4d27"
G24_DIR = "exploratory/wave24_track24g_k3a_collapse_restriction_pilot"
PDFFONTS = "/opt/homebrew/bin/pdffonts"


def toplevel():
    return subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=HERE, capture_output=True,
                          text=True, check=True).stdout.strip()


def extract(workdir):
    blob = subprocess.run(["git", "archive", "--format=tar", G24_COMMIT, G24_DIR], cwd=toplevel(),
                          capture_output=True, check=True).stdout
    with tarfile.open(fileobj=io.BytesIO(blob)) as tar:
        for member in tar.getmembers():
            if member.name.startswith("/") or ".." in Path(member.name).parts or not (member.isfile() or member.isdir()):
                raise ValueError(f"unsafe archive member {member.name}")
        tar.extractall(workdir, filter="data")
    return Path(workdir) / G24_DIR


def png_dpi(path):
    data = Path(path).read_bytes()
    k = data.find(b"pHYs")
    if k < 0:
        return None
    x, y, unit = struct.unpack(">IIB", data[k + 4:k + 13])
    return [round(x * 0.0254), round(y * 0.0254)] if unit == 1 else None


def main(workdir, cache, ledger):
    folder = extract(workdir)
    out = Path(workdir) / "reproduce_out"
    result = {"commit": G24_COMMIT, "folder": G24_DIR,
              "files": sorted(str(p.relative_to(folder)) for p in folder.rglob("*") if p.is_file())}
    # 1. reproduce.py into a separate directory, compared with the committed outputs
    proc, cpu, load = job(ledger, "replay24g:reproduce", [sys.executable, "-I", "reproduce.py", "--cache", cache,
                                                "--out", str(out)], folder)
    same = {}
    for name in ("stage1_rows.json", "results.json", "wave24_handoff.json"):
        a, b = (folder / name).read_bytes(), (out / name).read_bytes() if (out / name).exists() else b""
        same[name] = {"bytes_equal": a == b, "json_equal": bool(b) and json.loads(a) == json.loads(b),
                      "sha256_committed": hashlib.sha256(a).hexdigest()}
    result["reproduce"] = {"exit": proc.returncode, "cpu_s": cpu, "load": load,
                           "stdout_tail": proc.stdout.strip().splitlines()[-1:] if proc.stdout else [],
                           "outputs": same}
    # 2. pytest
    proc, cpu, load = job(ledger, "replay24g:pytest", [sys.executable, "-m", "pytest", "-p", "no:cacheprovider",
                                             "-W", "error", "-v"], folder)
    tail = proc.stdout.strip().splitlines()[-1] if proc.stdout.strip() else ""
    counts = {k: int(v) for v, k in re.findall(r"(\d+) (passed|failed|skipped|warnings?|errors?)", tail)}
    result["pytest"] = {"exit": proc.returncode, "cpu_s": cpu, "load": load,
                        "summary": re.sub(r" in [0-9.]+s", "", tail).strip("= "),
                        "passed": counts.get("passed", 0), "failed": counts.get("failed", 0),
                        "skipped": counts.get("skipped", 0),
                        "warnings": counts.get("warnings", counts.get("warning", 0))}
    # 3. Lean via 24G's checker (it rewrites lean_status.json inside the scratch copy only)
    proc, cpu, load = job(ledger, "replay24g:lean_check", [sys.executable, "-B", "lean_check.py"], folder)
    status = json.loads((folder / "lean_status.json").read_text()) if proc.returncode == 0 else {}
    result["lean"] = {"exit": proc.returncode, "cpu_s": cpu, "load": load,
                      "theorems": status.get("theorems"), "warnings": status.get("warnings"),
                      "sorry": status.get("sorry"), "mutations_rejected": status.get("mutations_rejected"),
                      "axioms": sorted({a for line in status.get("axiom_reports", [])
                                        if "[" in line for a in line.split("[", 1)[1].split("]")[0].split(", ")}),
                      "uses_native_decide": "native_decide" in (folder / "Certify.lean").read_text()}
    # 4. figure fonts and resolution
    pdf = folder / "figures" / "prime-inventory.pdf"
    fonts = subprocess.run([PDFFONTS, str(pdf)], capture_output=True, text=True, check=True).stdout
    names = sorted({line.split()[0].split("+")[-1] for line in fonts.splitlines()[2:] if line.strip()})
    result["figure"] = {"pdf_fonts": names, "arial_only": all(n.startswith("Arial") for n in names) and bool(names),
                        "png_dpi": png_dpi(folder / "figures" / "prime-inventory.png")}
    # 5. 24G's own CPU ledger
    rows = [line.split("\t") for line in (folder / "compute_ledger.tsv").read_text().splitlines()[1:] if line]
    result["ledger_24g"] = {"jobs": len(rows), "cpu_s_total": round(sum(float(r[4]) for r in rows), 3),
                            "max_load": max(float(r[2]) for r in rows),
                            "max_job_cpu_s": max(float(r[4]) for r in rows)}
    (HERE / "outputs").mkdir(exist_ok=True)
    (HERE / "outputs" / "replay_24g.json").write_text(json.dumps(result, indent=1, allow_nan=False) + "\n")
    print(json.dumps({k: result[k] for k in ("pytest", "lean", "figure", "ledger_24g")}, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:4])
