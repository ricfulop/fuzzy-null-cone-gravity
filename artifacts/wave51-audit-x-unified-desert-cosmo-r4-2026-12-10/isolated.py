"""Temporary isolated checkout of the audited baseline and child-process runners.

The audited reducer (R4 verdict.py) and the pinned AMD-01 gate are only ever executed
unchanged, in separate `python3 -I -B` child processes under `nice -n 10` with thread caps.
This module holds no physics; it only moves files, runs children and compares bytes.
"""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

LANE = Path(__file__).resolve().parent
REPO = LANE.parents[1]
GATE = json.loads((LANE / "design_gate.json").read_text())
BASELINE = GATE["baseline"]
R4_REL = GATE["audited_lane"]
MIRROR_REL = GATE["audited_mirror"]
PINS = GATE["audited_pins"]
CLOSURE = GATE["audited_claim"]
AMD_GATE_REL = PINS["amd01_gate"]["path"]
AMD_GATE_SHA = PINS["amd01_gate"]["uv_eft_gate_py_sha256"]
AMD_BOUNDS_SHA = PINS["amd01_gate"]["BOUNDS_SHA256"]
R4_VERDICT_SHA = PINS["task0_sha256"]["verdict.py"]
RESULT_FILES = ("results/evidence.json", "results/spark_boxes.json", "results/spark_controls.json")
SPARK_FILES = ("results/spark_boxes.json", "results/spark_controls.json")
AMD_STATUS_MAP = {
    "REJECT_SINGLE_CHANNEL": "EXCLUDED",
    "REJECT_COUPLED_SDP": "EXCLUDED",
    "FAIL_CLOSED_INVALID": "INVALID",
    "ADMISSIBLE": "ADMISSIBLE",
}
LEAN_VERSION = "4.36.0"


# ---------------------------------------------------------------- JSON helpers
def canonical_digest(value) -> str:
    """Same byte recipe as the audited reducer's canonical_digest (compact, sorted keys)."""
    raw = json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    return hashlib.sha256(raw).hexdigest()


def canonical_payload_bytes(value) -> bytes:
    """Same byte recipe as the audited reducer's canonical_payload_bytes (compact + newline)."""
    return (json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n").encode()


def r4_json_text(value) -> str:
    """Serialization R4's assemble.py uses for results/evidence.json."""
    return json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n"


def lane_json_text(value) -> str:
    """Serialization rule for this lane's own result files."""
    return json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n"


def sha256_bytes(raw: bytes) -> str:
    return hashlib.sha256(raw).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(Path(path).read_bytes())


def load_json(path: Path):
    return json.loads(Path(path).read_text())


def write_result_file(lane_dir: Path, rel: str, obj) -> None:
    """Write one of R4's result files in the byte format R4 archived it in."""
    path = Path(lane_dir) / rel
    if rel == "results/evidence.json":
        path.write_text(r4_json_text(obj))
    elif rel in SPARK_FILES:
        path.write_bytes(canonical_payload_bytes(obj))
    else:
        raise ValueError(f"not an R4 result file: {rel}")


def part_file(producer: str, measurements: dict, diagnostics: dict) -> dict:
    return {
        "schema": 1,
        "baseline": BASELINE,
        "producer": producer,
        "measurements": measurements,
        "diagnostics": diagnostics,
    }


def write_part(path: Path, obj: dict) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(lane_json_text(obj))


# ---------------------------------------------------------------- processes
def child_env(extra_path_dir: Path | None = None) -> dict:
    env = {k: v for k, v in os.environ.items()
           if k not in ("PYTHONPATH", "PYTHONHOME", "PYTHONSTARTUP", "LEAN_PATH")}
    env.update(
        OMP_NUM_THREADS="2",
        OPENBLAS_NUM_THREADS="2",
        MKL_NUM_THREADS="2",
        VECLIB_MAXIMUM_THREADS="2",
        PYTHONDONTWRITEBYTECODE="1",
        ELAN_OFFLINE="1",
    )
    if extra_path_dir is not None:
        env["PATH"] = str(extra_path_dir) + os.pathsep + env.get("PATH", "")
    return env


def run(cmd, *, cwd: Path, timeout: float, env: dict | None = None, stdin: bytes | None = None,
        log: Path | None = None) -> subprocess.CompletedProcess:
    """Run a child niced, with thread caps, capturing output; optionally append it to a log."""
    full = ["nice", "-n", "10", *[str(c) for c in cmd]]
    try:
        proc = subprocess.run(full, cwd=str(cwd), env=env or child_env(), input=stdin,
                              capture_output=True, timeout=timeout)
    except subprocess.TimeoutExpired as exc:
        proc = subprocess.CompletedProcess(full, returncode=124, stdout=exc.stdout or b"",
                                           stderr=(exc.stderr or b"") + b"\nTIMEOUT\n")
    if log is not None:
        with open(log, "ab") as fh:
            fh.write(b"$ " + " ".join(full[3:]).encode() + b"\n")
            fh.write(proc.stdout or b"")
            fh.write(proc.stderr or b"")
            fh.write(f"[exit {proc.returncode}]\n".encode())
    return proc


def git(*args, repo: Path = REPO, check: bool = True) -> subprocess.CompletedProcess:
    return subprocess.run(["git", "-C", str(repo), *map(str, args)], capture_output=True, text=True, check=check)


def find_lean() -> Path | None:
    """Lean 4.36.0: env LEAN, then PATH, then the elan toolchain directory under the home dir."""
    candidates = []
    if os.environ.get("LEAN"):
        candidates.append(Path(os.environ["LEAN"]))
    found = shutil.which("lean")
    if found:
        candidates.append(Path(found))
    candidates.append(Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.36.0" / "bin" / "lean")
    env = child_env()
    for cand in candidates:
        if not cand.is_file():
            continue
        try:
            out = subprocess.run([str(cand), "--version"], capture_output=True, text=True, env=env, timeout=60)
        except (OSError, subprocess.TimeoutExpired):
            continue
        if f"version {LEAN_VERSION}" in out.stdout:
            return cand
    return None


# ---------------------------------------------------------------- checkout
class Checkout:
    """A detached `git worktree` of the baseline in a scratch directory (create, use, remove)."""

    def __init__(self, work_dir: Path, name: str):
        self.path = Path(work_dir).resolve() / name

    def create(self) -> "Checkout":
        if self.path.exists():
            raise RuntimeError("isolated checkout directory already exists")
        git("worktree", "add", "--detach", self.path, BASELINE)
        head = git("rev-parse", "HEAD", repo=self.path).stdout.strip()
        if head != BASELINE:
            raise RuntimeError("isolated checkout HEAD is not the baseline")
        return self

    @property
    def lane(self) -> Path:
        return self.path / R4_REL

    def remove(self) -> None:
        if self.path.exists():
            git("worktree", "remove", "--force", self.path, check=False)
        git("worktree", "prune", check=False)

    def removed(self) -> bool:
        listed = set()
        for line in git("worktree", "list", "--porcelain").stdout.splitlines():
            if line.startswith("worktree "):
                listed.add(line[len("worktree "):])
        names = {str(self.path), os.path.realpath(self.path)}
        return (not self.path.exists()) and not (names & listed)

    def copy_lane(self, tag: str) -> Path:
        """Fresh sibling copy of R4's lane (so the reducer still finds the AMD-01 gate by walking parents)."""
        src = self.lane
        dst = src.parent / f"{src.name}__{tag}"
        if dst.exists():
            shutil.rmtree(dst)
        shutil.copytree(src, dst, ignore=shutil.ignore_patterns("__pycache__"))
        return dst

    def sanitize(self, text: str) -> str:
        for prefix in (str(self.path), os.path.realpath(self.path), str(Path.home())):
            text = text.replace(prefix, "<checkout>" if prefix != str(Path.home()) else "<home>")
        return text


def make_work_dir(work_dir: str | None, prefix: str) -> Path:
    if work_dir:
        path = Path(work_dir).resolve()
        path.mkdir(parents=True, exist_ok=True)
        return path
    return Path(tempfile.mkdtemp(prefix=prefix))


# ---------------------------------------------------------------- child programs
CHILD_REDUCE = r'''
import hashlib, json, sys
from pathlib import Path
lane = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(lane))
import verdict
src = Path(verdict.__file__).resolve()
out = {"verdict_py_sha256": hashlib.sha256(src.read_bytes()).hexdigest(),
       "verdict_py_in_lane": src.parent == lane}
ev = json.loads((lane / "results" / "evidence.json").read_text())
try:
    res = verdict.reduce(ev)
except BaseException as exc:
    out.update(crashed=True, label=None, output=None,
               reason="reduce raised " + type(exc).__name__ + ": " + str(exc))
else:
    out["crashed"] = False
    out["label"] = res.get("verdict")
    out["output"] = json.loads(json.dumps(res, sort_keys=True))
    if res.get("verdict") == verdict.INVALID:
        try:
            verdict._reduce(ev)
            out["reason"] = "reduce returned INVALID; _reduce raised nothing"
        except BaseException as exc:
            out["reason"] = type(exc).__name__ + ": " + str(exc)
    else:
        failed = []
        for key, val in sorted(res.get("pillars", {}).items()):
            if val is not True:
                failed.append("pillar " + key)
        for key, val in sorted(res.get("diagnostics", {}).items()):
            if val is False:
                failed.append(key)
            elif isinstance(val, dict):
                failed.extend(key + "." + k for k, v in sorted(val.items()) if v is False)
        out["reason"] = "all pillars true" if not failed else "false: " + ", ".join(failed)
print(json.dumps(out, sort_keys=True))
'''

CHILD_GATE = r'''
import hashlib, importlib.util, json, sys
from pathlib import Path
gate_py = Path(sys.argv[1]).resolve()
want_file, want_bounds = sys.argv[2], sys.argv[3]
if hashlib.sha256(gate_py.read_bytes()).hexdigest() != want_file:
    raise SystemExit("pinned gate file SHA-256 mismatch")
raw_bounds = (gate_py.parent / "results" / "gate_bounds.json").read_bytes()
if hashlib.sha256(raw_bounds).hexdigest() != want_bounds:
    raise SystemExit("gate_bounds.json SHA-256 mismatch")
spec = importlib.util.spec_from_file_location("pinned_amd01_gate_probe_a", gate_py)
mod = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = mod
spec.loader.exec_module(mod)
if getattr(mod, "BOUNDS_SHA256", None) != want_bounds:
    raise SystemExit("BOUNDS_SHA256 mismatch")
bounds = mod.load_certified_bounds(gate_py.parent)
if bounds.get("sha256") != want_bounds:
    raise SystemExit("loaded bounds SHA-256 mismatch")
out = []
for payload in json.load(sys.stdin):
    r = mod.evaluate_uv_vacuum(payload, bounds=bounds)
    out.append({"status": r["status"], "admissible": r["admissible"],
                "min_coupled_margin": r.get("min_coupled_margin")})
print(json.dumps(out, sort_keys=True))
'''

CHILD_LEAN = r'''
import json, sys
from pathlib import Path
lane = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(lane))
import lean_check
res = lean_check.check()
print(json.dumps(res, sort_keys=True))
'''


def reduce_in_child(checkout: Checkout, lane_dir: Path, timeout: float = 900, log: Path | None = None) -> dict:
    """Run the copy's unchanged verdict.reduce on its results/evidence.json in an isolated child."""
    proc = run([sys.executable, "-I", "-B", "-c", CHILD_REDUCE, lane_dir], cwd=lane_dir,
               timeout=timeout, log=log)
    if proc.returncode != 0:
        tail = checkout.sanitize((proc.stderr or b"").decode(errors="replace").strip().splitlines()[-1:][0]
                                 if (proc.stderr or b"").strip() else f"exit {proc.returncode}")
        return {"crashed": True, "label": None, "output": None, "reason": "child failed: " + tail,
                "verdict_py_sha256": None, "verdict_py_in_lane": False}
    res = json.loads(proc.stdout)
    res["reason"] = checkout.sanitize(res.get("reason", ""))
    return res


def score_payloads_in_child(checkout: Checkout, payloads: list[dict], timeout: float = 900,
                            log: Path | None = None) -> list[dict]:
    """Score payloads with the pinned AMD-01 gate of the isolated checkout (SHA-verified first)."""
    gate_py = checkout.path / AMD_GATE_REL
    proc = run([sys.executable, "-I", "-B", "-c", CHILD_GATE, gate_py, AMD_GATE_SHA, AMD_BOUNDS_SHA],
               cwd=gate_py.parent, timeout=timeout, stdin=json.dumps(payloads).encode(), log=log)
    if proc.returncode != 0:
        raise RuntimeError("pinned gate child failed: " + checkout.sanitize((proc.stderr or b"").decode()[-400:]))
    out = json.loads(proc.stdout)
    if len(out) != len(payloads):
        raise RuntimeError("pinned gate child returned the wrong number of scores")
    return out


def lean_in_child(checkout: Checkout, lean_bin: Path, timeout: float = 2400, log: Path | None = None) -> dict:
    lane_dir = checkout.lane
    proc = run([sys.executable, "-I", "-B", "-c", CHILD_LEAN, lane_dir], cwd=lane_dir, timeout=timeout,
               env=child_env(lean_bin.parent), log=log)
    if proc.returncode != 0:
        return {"ok": False, "theorems": 0, "mutations_killed": 0,
                "error": checkout.sanitize((proc.stderr or b"").decode(errors="replace")[-400:])}
    res = json.loads(proc.stdout)
    res["ok"] = True
    return res
