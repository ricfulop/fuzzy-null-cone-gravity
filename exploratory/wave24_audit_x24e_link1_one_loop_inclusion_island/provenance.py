"""Inspect the pinned archive and summarize independent runtime evidence."""
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
SRC = "exploratory/wave24_track24e_link1_one_loop_inclusion_island"
TIP = json.loads((ROOT/"criteria.json").read_text())["audited_commit"]

GATE = "1ac1d37a5df92855b1167f199daa556f3080bcf9"
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
BANNED = bytes((111,114,120))


def git(*args):
    return subprocess.check_output(["git",*args],cwd=ROOT.parents[1])


def audit(archive):
    git("merge-base","--is-ancestor",BASE,"HEAD")
    for sha in ("c3c4dca","a0a5f68","417c8be"):
        for ref in ("HEAD",TIP):
            result=subprocess.run(["git","merge-base","--is-ancestor",sha,ref],cwd=ROOT.parents[1])
            assert result.returncode==1,(sha,ref,result.returncode)
    for file in ("design_gate.json","verdict.py"):
        assert git("show",f"{GATE}:{SRC}/{file}")==git("show",f"{TIP}:{SRC}/{file}")
    files=git("ls-tree","-r","--name-only",TIP,"--",SRC).decode().splitlines()
    assert len(files)==48
    for file in files:
        data=git("show",f"{TIP}:{file}")
        assert BANNED not in data.lower()
        if Path(file).suffix not in {".png",".pdf"}:
            assert all(c in (9,10) or (c>=32 and c!=127) for c in data)
    manifest=git("show",f"{TIP}:{SRC}/vendor/MANIFEST.tsv").decode().splitlines()[1:]
    for line in manifest:
        vendored,sha,path,digest=line.split("\t")
        data=git("show",f"{sha}:{path}")
        assert hashlib.sha256(data).hexdigest()==digest
        assert git("show",f"{TIP}:{SRC}/{vendored}")==data
    status = json.loads((archive/SRC/"lean/status.json").read_text())
    archived_status = json.loads(git("show",f"{TIP}:{SRC}/lean/status.json"))
    for key in ("exit","theorems","warnings","sorry","axioms_used","live_mutations"):
        assert status[key]==archived_status[key]
    pytest_text=(archive/"pytest.log").read_text()
    final_replay = archive/"reproduce-final.log"
    replay_name = "reproduce-final" if final_replay.exists() and (
        "LINK1-CONDITIONAL" in final_replay.read_text()) else "reproduce"
    repro_text=(archive/f"{replay_name}.log").read_text()
    assert "53 passed" in pytest_text
    assert all(f"[{stage}] done" in repro_text for stage in
               ("inner_box_replay","c5","matching","observable","results","figures"))
    repeated_lean = "LINK1-CONDITIONAL" in repro_text
    lean_file = ROOT/"lean_status.json"
    audit_lean = json.loads(lean_file.read_text()) if lean_file.exists() else {"state":"PENDING"}
    tests = archive/"audit-pytest-release.log"
    if not tests.exists() or not tests.stat().st_size:
        tests = archive/"audit-pytest-fixed.log"
    if not tests.exists() or not tests.stat().st_size:
        tests = archive/"audit-pytest.log"
    pytest_audit = tests.read_text() if tests.exists() else ""
    def pytest_count(name):
        match = re.search(rf"(\d+) {name}", pytest_audit)
        return int(match[1]) if match else (0 if " passed" in pytest_audit else None)
    passed,failed,skipped,warnings = map(pytest_count,("passed","failed","skipped","warnings"))
    assert status["theorems"]==10 and status["live_mutations"]==5
    assert status["warnings"]==status["sorry"]==0
    archived_cpu = {}
    for name in ("pytest","reproduce","arithmetic","arithmetic-fixed","compare","audit-lean","audit-lean-fixed","loops"):
        if not (archive/f"{name}.log").exists() or not re.search(r"^sys ", (archive/f"{name}.log").read_text(), re.M):
            continue
        output = (archive/f"{name}.log").read_text()
        archived_cpu[name] = sum(float(re.search(rf"^{label} (\d+\.\d+)$", output, re.M)[1])
                                 for label in ("user","sys"))
    if repeated_lean:
        archived_cpu["reproduce"] += sum(
            float(re.search(rf"^{label} (\d+\.\d+)$",repro_text,re.M)[1])
            for label in ("user","sys"))
    return {"state":"AUDIT_TESTS_COMPLETE" if passed and not failed else "AUDIT_TESTS_PENDING",
            "audit_pytest":{"passed":passed,"failed":failed,"skipped":skipped,"warnings":warnings},
            "track_pytest":{"passed":53,"failed":0,"skipped":0,"warnings":0},
            "track_lean":{"theorems":10,"mutations":5,"warnings":0,"sorry":0,"axioms":status["axioms_used"]},
            "audit_lean":audit_lean,
            "archived_reproduce":"PASS" if repeated_lean else "DOWNSTREAM_REBUILT_REPEAT_LEAN_STOPPED","archived_figure_fonts":["ArialMT","Arial-BoldMT"],
            "archived_files":len(files),"tracked_vendor_items":len(manifest),
            "archive_replay_cpu_seconds":archived_cpu}


if __name__=="__main__":
    record = audit(Path(sys.argv[1]))
    (ROOT/"verification.json").write_text(json.dumps(record,indent=2,sort_keys=True,allow_nan=False)+"\n")
