"""Pinned Wave 14 source access and strict JSON output."""

import hashlib
from contextlib import contextmanager
import importlib
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
GATE0 = "2e64ac64e1ea8be85bcbd61117dd4b0f1fe780dd"
GATE3 = "89cf71b102ab93445035fc9917d84d5a8a8e188f"
GATE56 = "90ccf207dba76260721ac9f98326e2b9e073a5d5"
PATHS = {
    GATE0: "wave14_gate0_hardening_and_dispatch",
    GATE3: "wave14_gate3_nonlinear_corner_regulator",
    GATE56: "wave14_gate5_6_noncl_ikkt_and_cosmology",
}


def repo():
    return Path(subprocess.check_output(
        ["git", "rev-parse", "--show-toplevel"], text=True).strip())


def prior_bytes(root, gate, filename):
    return subprocess.check_output(
        ["git", "show", f"{gate}:exploratory/{PATHS[gate]}/{filename}"], cwd=root)


def prior_json(root, gate, filename):
    return json.loads(prior_bytes(root, gate, filename))


@contextmanager
def load_sources(root, files, modules):
    """Load audited Git blobs into an ephemeral import directory."""
    with TemporaryDirectory(prefix="wave15e-") as temp:
        names = set()
        for gate, filenames in files.items():
            for filename in filenames:
                (Path(temp)/filename).write_bytes(prior_bytes(root, gate, filename))
                if filename.endswith(".py"):
                    names.add(Path(filename).stem)
        saved = {name:sys.modules.pop(name) for name in names if name in sys.modules}
        sys.path.insert(0, temp)
        try:
            loaded = [importlib.import_module(name) for name in modules]
            # The loader consults its adjacent manifest at each access.
            yield loaded
        finally:
            sys.path.remove(temp)
            for name in names:
                sys.modules.pop(name,None)
            sys.modules.update(saved)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dump(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(data, indent=2, allow_nan=False, default=lambda x:x.item())+"\n")
    temporary.replace(path)
