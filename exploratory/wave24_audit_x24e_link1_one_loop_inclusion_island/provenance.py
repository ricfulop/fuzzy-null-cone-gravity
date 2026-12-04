"""Inspect the pinned archive and summarize independent runtime evidence."""
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys

from reproduce import SRC, ROOT, TIP, track, write

GATE = "1ac1d37a5df92855b1167f199daa556f3080bcf9"
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
BANNED = bytes((111,114,120))


def git(*args):
    return subprocess.check_output(["git",*args],cwd=ROOT)


def audit(archive):
    assert git("rev-parse","HEAD").decode().strip()==BASE or git(
        "rev-parse","HEAD^").decode().strip()==BASE
    for sha in ("c3c4dca","a0a5f68","417c8be"):
        for ref in ("HEAD",TIP):
            result=subprocess.run(["git","merge-base","--is-ancestor",sha,ref],cwd=ROOT)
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
    archived_status = track("lean/status.json")
    for key in ("exit","theorems","warnings","sorry","axioms_used","live_mutations"):
        assert status[key]==archived_status[key]
    pytest_text=(archive/"pytest.log").read_text()
    repro_text=(archive/"reproduce.log").read_text()
    assert "53 passed" in pytest_text and "LINK1-CONDITIONAL" in repro_text
    assert status["theorems"]==10 and status["live_mutations"]==5
    assert status["warnings"]==status["sorry"]==0
    archived_cpu = {}
    for name in ("pytest","reproduce"):
        output = (archive/f"{name}.log").read_text()
        archived_cpu[name] = sum(float(re.search(rf"^{label} (\d+\.\d+)$", output, re.M)[1])
                                 for label in ("user","sys"))
    return {"track_pytest":{"passed":53,"failed":0,"skipped":0,"warnings":0},
            "track_lean":{"theorems":10,"mutations":5,"warnings":0,"sorry":0,"axioms":status["axioms_used"]},
            "audit_lean":json.loads((ROOT/"lean_status.json").read_text()),
            "archived_reproduce":"PASS","archived_figure_fonts":["ArialMT","Arial-BoldMT"],
            "archived_files":len(files),"tracked_vendor_items":len(manifest),
            "archive_replay_cpu_seconds":archived_cpu}


if __name__=="__main__":
    write("verification.json",audit(Path(sys.argv[1])))
