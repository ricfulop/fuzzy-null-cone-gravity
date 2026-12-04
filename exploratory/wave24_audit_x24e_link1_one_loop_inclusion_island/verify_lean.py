"""Compile exact arithmetic and three deliberately false statements."""
from pathlib import Path
import os
import re
import subprocess
import time

from reproduce import write

ROOT = Path(__file__).resolve().parent
LEAN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")


def compile_text(text):
    while os.getloadavg()[0]>16:
        time.sleep(5)
    return subprocess.run([str(LEAN),"--stdin"], input=text, capture_output=True, text=True, timeout=45)


def verify():
    source = (ROOT/"Audit.lean").read_text()
    assert not re.search(r"\b(sorry|native_decide)\b",source)
    valid = compile_text(source)
    log = valid.stdout+valid.stderr
    assert valid.returncode==0 and "warning:" not in log, log
    axioms = sorted(set(ax for line in re.findall(r"depends on axioms: \[(.*?)\]",log)
                        for ax in line.split(", ")))
    assert set(axioms)<={"propext","Classical.choice","Quot.sound"}
    mutations = {}
    for old,new in (("[8, 12, 14, 16]","[8, 10, 14, 16]"),
                    ("137345 /","137346 /"),("(64 : Rat) < 256","(64 : Rat) < 32")):
        assert source.count(old)==1
        altered = compile_text(source.replace(old,new))
        assert altered.returncode!=0 and "error:" in altered.stdout+altered.stderr
        mutations[old] = next(line for line in (altered.stdout+altered.stderr).splitlines() if "error:" in line)
    return dict(theorems=len(re.findall("^theorem ",source,re.M)), warnings=0,sorry=0,
                axioms=axioms,mutations=mutations)


if __name__=="__main__":
    write("lean_status.json",verify())
