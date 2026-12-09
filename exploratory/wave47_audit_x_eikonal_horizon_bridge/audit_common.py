"""Shared helpers of the W47-XEIKONAL audit lane (paths, git plumbing, strict JSON, environments).

Nothing here imports the audited W46 lane or a W45 lane. Audited files are read as git blobs or bytes.
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
RESULTS = LANE / "results"
FIGURES = LANE / "figures"
GATE_PATH = LANE / "design_gate.json"

TASK0_FREEZE = "c3ed03807ef78f0138c71eb22fb03b402c4e9805"
THREAD_ENV = {
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "VECLIB_MAXIMUM_THREADS": "1",
}


class IncompleteAuditError(RuntimeError):
    """An audit input is missing, malformed or differs from its pin; no result is written."""


def _reject_constant(token: str) -> Any:
    raise ValueError(f"non-finite JSON constant: {token!r}")


def load_strict_json_text(text: str) -> Any:
    return json.loads(text, parse_constant=_reject_constant)


def load_strict_json(path: Path) -> Any:
    return load_strict_json_text(Path(path).read_text(encoding="utf-8"))


def dumps_strict(obj: Any) -> str:
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"


def write_json(path: Path, obj: Any) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(dumps_strict(obj), encoding="utf-8")


GATE: dict[str, Any] = load_strict_json(GATE_PATH)
AUD = GATE["audited"]
W46_LANE_REL = AUD["lane_relpath"].rstrip("/")
W46_MIRROR_REL = AUD["mirror_relpath"].rstrip("/")
LANE_REL = GATE["lane_relpath"].rstrip("/")
MIRROR_REL = GATE["mirror_relpath"].rstrip("/")
W46_FREEZE = AUD["task0_freeze_commit"]
W46_FINAL = AUD["final_commit"]
MAIN = AUD["merged_main_commit"]
W46_BASE = AUD["author_base_commit"]
XF_REL = GATE["related_read_only_lanes"]["w46_xfermionscat_audit"]["lane_relpath"].rstrip("/")
P3D_REL = GATE["related_read_only_lanes"]["w45_principal3d"]["lane_relpath"].rstrip("/")
FS_REL = GATE["related_read_only_lanes"]["w45_fermionscat"]["lane_relpath"].rstrip("/")


def child_env(extra: dict[str, str] | None = None) -> dict[str, str]:
    env = dict(os.environ)
    env.update(THREAD_ENV)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["PYTHONHASHSEED"] = "0"
    if extra:
        env.update(extra)
    return env


def run(cmd: list[str], cwd: Path | None = None, *, input_text: str | None = None,
        timeout: float | None = None, env: dict[str, str] | None = None) -> subprocess.CompletedProcess[str]:
    return subprocess.run(cmd, cwd=None if cwd is None else str(cwd), input=input_text, text=True,
                          capture_output=True, timeout=timeout, env=env if env is not None else child_env(),
                          check=False)


def repo_root() -> Path:
    res = run(["git", "rev-parse", "--show-toplevel"], cwd=LANE)
    if res.returncode != 0:
        raise RuntimeError("not inside a git work tree")
    return Path(res.stdout.strip())


REPO = repo_root()


def git(*args: str, cwd: Path | None = None) -> subprocess.CompletedProcess[str]:
    return run(["git", *args], cwd=cwd or REPO)


def git_ok(*args: str, cwd: Path | None = None) -> str:
    res = git(*args, cwd=cwd)
    if res.returncode != 0:
        raise RuntimeError(f"git {' '.join(args)} failed: {res.stderr.strip()}")
    return res.stdout


def git_blob(commit: str, relpath: str, cwd: Path | None = None) -> bytes:
    res = subprocess.run(["git", "cat-file", "blob", f"{commit}:{relpath}"], cwd=str(cwd or REPO),
                         capture_output=True, check=False, env=child_env())
    if res.returncode != 0:
        raise FileNotFoundError(f"{commit[:8]}:{relpath}")
    return res.stdout


def git_text(commit: str, relpath: str) -> str:
    return git_blob(commit, relpath).decode("utf-8")


def is_ancestor(a: str, b: str, cwd: Path | None = None) -> bool:
    return git("merge-base", "--is-ancestor", a, b, cwd=cwd).returncode == 0


def tree_blobs(commit: str, prefix: str, cwd: Path | None = None) -> dict[str, str]:
    """Map path relative to prefix -> blob id for every file under prefix at commit."""
    out: dict[str, str] = {}
    txt = git_ok("ls-tree", "-r", commit, "--", prefix + "/", cwd=cwd)
    for ln in txt.splitlines():
        meta, path = ln.split("\t", 1)
        _mode, typ, oid = meta.split()
        if typ == "blob":
            out[path[len(prefix) + 1:]] = oid
    return out


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(Path(path).read_bytes())


def lean_binary() -> str:
    return str(Path.home() / ".elan" / "bin" / "lean")


def lean_env() -> dict[str, str]:
    env = child_env({"ELAN_OFFLINE": "1"})
    env["PATH"] = f"{Path.home() / '.elan' / 'bin'}:{env.get('PATH', '')}"
    return env


def lean_version() -> str:
    res = run([lean_binary(), "--version"], env=lean_env(), timeout=60)
    line = res.stdout.strip().splitlines()[0] if res.stdout.strip() else ""
    # Keep semver and commit only (no host platform string).
    ver = line.split("(version ", 1)[1].split(",", 1)[0] if "(version " in line else ""
    commit = line.split("commit ", 1)[1].split(",", 1)[0] if "commit " in line else ""
    return f"{ver}+{commit}"


def python_tag() -> str:
    return f"{sys.version_info.major}.{sys.version_info.minor}.{sys.version_info.micro}"


def rel_close(a: float, b: float, rel: float, abs_tol: float = 0.0) -> bool:
    return abs(a - b) <= rel * max(abs(a), abs(b)) + abs_tol


def rel_dev(a: float, b: float) -> float:
    den = max(abs(a), abs(b))
    return 0.0 if den == 0.0 else abs(a - b) / den


def round_sig(x: float, sig: int = 13) -> float:
    if x == 0.0 or not (x == x) or x in (float("inf"), float("-inf")):
        return x
    return float(f"{x:.{sig}g}")


# ----------------------------------------------------------------------------------------------- child replay
CHILD = LANE / "w46_child_replay.py"


def w46_lane_abs() -> Path:
    return REPO / W46_LANE_REL


def run_child(ops: list[dict[str, Any]], timeout: float = 6 * 3600) -> list[dict[str, Any]]:
    """Run the W46 evaluator replay harness in its own isolated interpreter and return its JSON response."""
    import tempfile

    with tempfile.TemporaryDirectory(prefix="w47x-child-") as tmp:
        req = Path(tmp) / "request.json"
        res = Path(tmp) / "response.json"
        req.write_text(json.dumps(ops, allow_nan=False), encoding="utf-8")
        proc = subprocess.run([sys.executable, "-I", "-B", str(CHILD), str(w46_lane_abs()), str(req), str(res)],
                              capture_output=True, text=True, timeout=timeout, env=child_env(), check=False)
        if proc.returncode != 0:
            raise RuntimeError(f"child replay failed: {proc.stderr[-2000:]}")
        return json.loads(res.read_text(encoding="utf-8"))


def run_w46_verdict(inputs: dict[str, Any]) -> dict[str, Any]:
    """Run the frozen W46 verdict.py (f84ba1e7 bytes, with its own design_gate.json) on an input set."""
    import tempfile

    with tempfile.TemporaryDirectory(prefix="w47x-reducer-") as tmp:
        lane = Path(tmp) / "w46"
        lane.mkdir()
        for name in ("verdict.py", "design_gate.json"):
            (lane / name).write_bytes(git_blob(W46_FINAL, f"{W46_LANE_REL}/{name}"))
        src = lane / "in.json"
        dst = lane / "out.json"
        src.write_text(json.dumps(inputs, indent=2, sort_keys=True, allow_nan=False), encoding="utf-8")
        proc = subprocess.run([sys.executable, "-I", "-B", str(lane / "verdict.py"), str(src), str(dst)],
                              capture_output=True, text=True, timeout=600, env=child_env(), check=False)
        if proc.returncode != 0:
            raise RuntimeError(f"W46 reducer failed: {proc.stderr[-2000:]}")
        return load_strict_json(dst)


def build_w46_inputs(e1: dict[str, bool], e2: dict[str, bool], e3: dict[str, bool]) -> dict[str, Any]:
    """W46 verdict-input document with the given E1/E2/E3 flags; deliverables and scope invariants are carried
    from the committed W46 results/verdict_inputs.json (the faithful replay passes them)."""
    base = load_strict_json_text(git_text(W46_FINAL, f"{W46_LANE_REL}/results/verdict_inputs.json"))
    doc = json.loads(json.dumps(base))
    for key, flags in (("pillar_E1", e1), ("pillar_E2", e2), ("pillar_E3", e3)):
        if set(flags) != set(doc[key]):
            raise IncompleteAuditError(f"{key} keys differ from the W46 input contract")
        doc[key] = {k: bool(v) for k, v in flags.items()}
    return doc


def w46_committed_pair() -> tuple[str, str]:
    v = load_strict_json_text(git_text(W46_FINAL, f"{W46_LANE_REL}/results/verdict.json"))
    return v["verdict"], v["sub_verdict"]
