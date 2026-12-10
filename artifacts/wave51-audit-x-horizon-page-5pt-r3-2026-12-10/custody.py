"""Read-only custody checks for the squash-merged source and its replay logs."""
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys

SOURCE_LANE = "exploratory/wave51_horizon_page_5pt_r3"
SOURCE_MIRROR = "artifacts/wave51-horizon-page-5pt-r3-2026-12-09"
BASE = "4b25cbf21277e8771a0e5bfd1f920d5859507fee"
SOURCE_FREEZE = "bd8b3bed395f734383b437c2d9bbfa3f395e2783"
SOURCE_SNAPSHOT = "c2cddbcfbe026ceadc12ad3fa94be4fdd106a819"
SOURCE_SHA = "9e573262e7e9ac04bf981aefbfef236baecb25a0d6271df6908f1a1bba09c1c6"
COMPUTE_BASE = "1f63a926e7cb3d70c21635b74ee96f8847aefbf9"
FORBIDDEN = ("c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
             "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
             "417c8bef2b3726c30a28f50eb7ae417347029945", COMPUTE_BASE)
FROZEN = ("design_gate.json","verdict.py","tests/test_gate.py")


def git(repo,*args):
    return subprocess.check_output(["git","-C",str(repo),*args])


def ancestor(repo,sha,dest="HEAD"):
    return subprocess.run(["git","-C",str(repo),"merge-base","--is-ancestor",sha,dest],
                          capture_output=True,check=False).returncode


def files(path):
    return {p.relative_to(path).as_posix():sha256(p.read_bytes()).hexdigest()
            for p in sorted(path.rglob("*")) if p.is_file()}


def source_check(repo):
    source = repo/SOURCE_LANE
    original = files(source)
    if original != files(repo/SOURCE_MIRROR) or len(original)!=63:
        raise ValueError("Squash-merged source mirror mismatch")
    for name in FROZEN:
        if (source/name).read_bytes()!=git(repo,"show",SOURCE_FREEZE+":"+SOURCE_LANE+"/"+name):
            raise ValueError("Source Task-0 blob drift")
    if git(repo,"rev-parse",SOURCE_SNAPSHOT+"^").decode().strip()!=COMPUTE_BASE:
        raise ValueError("Unexpected source compute parent")
    for name in git(repo,"diff-tree","--no-commit-id","--name-only","-r",SOURCE_SNAPSHOT).decode().splitlines():
        if (repo/name).read_bytes()!=git(repo,"show",SOURCE_SNAPSHOT+":"+name):
            raise ValueError("Source compute snapshot blob drift")
    packet = (source/"results/spark_payload.json").read_bytes()
    raw = gzip.decompress((source/"results/spark_transport.txt.gz").read_bytes())
    ledger = json.loads((source/"results/spark_ledger.json").read_bytes())
    if sha256(packet).hexdigest()!=SOURCE_SHA or sha256(raw).hexdigest()!=ledger["transport_sha256"]:
        raise ValueError("Source transport or payload digest drift")
    if any(ancestor(repo,sha,BASE)!=1 for sha in FORBIDDEN):
        raise ValueError("Unexpected forbidden source ancestry")
    return {"source_freeze_blobs_match":True,"source_compute_blobs_match":True,
            "source_files_per_copy":len(original),"combined_source_and_mirror_files":2*len(original),
            "source_freeze_ancestor_exit":ancestor(repo,SOURCE_FREEZE,BASE),
            "source_payload_sha256":SOURCE_SHA,"source_transport_sha256":sha256(raw).hexdigest()}


def isolated_logs(folder):
    repo = folder/"source"
    if git(repo,"rev-parse","HEAD").decode().strip()!=BASE:
        raise ValueError("The isolated checkout is not the merged source")
    audit = source_check(repo)
    tests = (folder/"pytest.log").read_text()
    count = re.search(r"=+ (\d+) passed in ([\d.]+)s",tests)
    if not count or count[1]!="139":
        raise ValueError("Source test suite did not pass all 139 tests")
    portable = json.loads((folder/"portable.log").read_text().splitlines()[-1])
    archived = json.loads((repo/SOURCE_LANE/"results/lean.json").read_bytes())
    if portable["verdict"]!="HORIZON_5PT_R3_VERIFIED" or (archived["theorems"],archived["rejected"])!=(98,116):
        raise ValueError("Source portable replay did not establish the intended verdict")
    full = (folder/"replay.log").read_text()
    if "merge-base" not in full or SOURCE_FREEZE not in full or "non-zero exit status 1" not in full:
        raise ValueError("Unexpected source Git-aware replay error")
    return {**audit,"source_commit":BASE,"source_freeze_commit":SOURCE_FREEZE,
            "source_snapshot_commit":SOURCE_SNAPSHOT,"source_pytest_passed":int(count[1]),
            "source_pytest_seconds":float(count[2]),"source_portable_label":portable["verdict"],
            "source_lean_theorems":archived["theorems"],"source_lean_mutants_rejected":archived["rejected"],
            "source_full_replay_exit":1,"source_portable_replay_exit":0,
            "source_full_replay_reason":"Source freeze commit is outside the squash merge ancestry. Its frozen blobs and the compute snapshot blobs match the merged source."}


if __name__=="__main__":
    print(json.dumps(isolated_logs(Path(sys.argv[1])),indent=2,sort_keys=True))
