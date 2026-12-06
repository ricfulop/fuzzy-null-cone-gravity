"""Invoke the archived classifier in its own interpreter and compare the bank."""
import argparse
import json
from pathlib import Path
import subprocess

from reproduce import ROOT, load_guard, write

parser = argparse.ArgumentParser()
parser.add_argument("archive", type=Path)
if __name__=="__main__":
    args = parser.parse_args()
    load_guard()
    bank = (ROOT/"adversarial_records.json").read_text()
    driver = """
import json, sys
from c5_interface import Interface
interface=Interface()
print(json.dumps({k:interface.classify(v)["class"] for k,v in json.load(sys.stdin).items()}))
"""
    archived = json.loads(subprocess.check_output(["./py.sh","-c",driver],cwd=args.archive,text=True,input=bank))
    own=json.loads((ROOT/"arithmetic.json").read_text())["adversarial"]
    result = {k:{"archived_class":v,**own[k]} for k,v in archived.items()}
    assert all(v["archived_class"]==v["frozen_logic"][0] for v in result.values())
    write("adversarial_comparison.json",result)
