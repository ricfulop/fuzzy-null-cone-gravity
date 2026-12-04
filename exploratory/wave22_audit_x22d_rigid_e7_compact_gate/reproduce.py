"""Recompute X22D with the pinned audit input available in a local git checkout."""

import argparse
import io
import os
import subprocess
import sys
import tarfile
import time
from pathlib import Path

from handoff import HERE, dump, fit_handoff, load

SOURCE = Path("exploratory") / "wave22_track22d_rigid_e7_compact_gate"
PIN = "da85b62b5a0ac2fb0f006e22fec8b226ade3729f"
REPLAY = HERE / ".replay"
ENV = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2",
           TORCH_NUM_THREADS="4", ELAN_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1")
PY = [sys.executable, "-I", "-B"]
PY_LOCAL = [sys.executable, "-B"]
PYTEST = ["-m","pytest","-p","no:cacheprovider","-W","error","-v"]
UV = ["uv","run","--isolated","--no-project","--offline"]
GEOMETRY = UV+["--with","passagemath-singular==10.8.15","--with","sympy==1.14.0","python","-I","-B"]
FLINT = UV+["--with","python-flint==0.9.0","python","-I","-B"]


def run(args, cwd=HERE, stdout=None):
    while os.getloadavg()[0]>16:
        time.sleep(20)
    print("running", *args, flush=True)
    subprocess.run(args,cwd=cwd,env=ENV,stdout=stdout,
                   stderr=subprocess.STDOUT if stdout else None,check=True,timeout=900)


def open_archive(repo):
    if REPLAY.exists():
        raise FileExistsError(f"{REPLAY} already exists")
    for ref in ("c3c4dca","a0a5f68","417c8be"):
        check = subprocess.run(["git","-C",str(repo),"merge-base","--is-ancestor",ref,PIN],
                               env=ENV,timeout=60)
        assert check.returncode==1, (ref,check.returncode)
    raw = subprocess.check_output(["git","-C",str(repo),"archive",PIN,str(SOURCE)],env=ENV,timeout=60)
    with tarfile.open(fileobj=io.BytesIO(raw)) as archive:
        REPLAY.mkdir()
        for member in archive.getmembers():
            path = Path(member.name)
            if not path.is_relative_to(SOURCE) or not member.isfile():
                continue
            target = REPLAY / path.relative_to(SOURCE)
            target.parent.mkdir(parents=True,exist_ok=True)
            with archive.extractfile(member) as src:
                target.write_bytes(src.read())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo",type=Path,default=HERE,help="local git checkout with the audited object")
    location = parser.parse_args().repo.resolve()
    repo = Path(subprocess.check_output(["git","-C",str(location),"rev-parse","--show-toplevel"],
                                       text=True,env=ENV,timeout=60).strip())
    open_archive(repo)
    try:
        with (HERE/"archive_pytest.txt").open("w") as log:
            run(PY_LOCAL+PYTEST+["test_gate.py","test_track22d.py"],cwd=REPLAY,stdout=log)
        run(PY_LOCAL+["check_archive.py",str(repo)])
        run(GEOMETRY+["geometry_audit.py"])
        run(PY+["spectrum.py"])
        run(FLINT+["replay_integrals.py"])
        archived_scan = REPLAY/"c09_scan.json"
        pinned_scan = archived_scan.read_bytes()
        try:
            run(PY+["c09_scan.py"],cwd=REPLAY)
            data = load(".replay/c09_scan.json")
            data.pop("cpu_seconds")
            dump(HERE/"c09_replay.json",data)
        finally:
            archived_scan.write_bytes(pinned_scan)
        dump(HERE/"wave23_handoff.json",fit_handoff())
    finally:
        for p in sorted(REPLAY.rglob("*"),key=lambda p:len(p.parts),reverse=True):
            if p.is_dir():
                p.rmdir()
            else:
                p.unlink()
        REPLAY.rmdir()
    with (HERE/"audit_pytest.txt").open("w") as log:
        run(PY_LOCAL+PYTEST+["test_audit.py"],stdout=log)


if __name__ == "__main__":
    main()
