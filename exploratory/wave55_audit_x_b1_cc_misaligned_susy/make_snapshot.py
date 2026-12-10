"""Build an isolated, single-parent compute snapshot from the audit source."""
import gzip
import json
import os
from pathlib import Path
import subprocess
import tempfile

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
PARENT="1f63a926e7cb3d70c21635b74ee96f8847aefbf9"
PATHS=("spectrum.py","expansion.py","prepare_inputs.py","spark.py","run_spark.sh","spark_plan.json","inputs/likelihood.json")


def create(ref, supplemental=False):
    with tempfile.TemporaryDirectory() as td:
        env=os.environ|{"GIT_INDEX_FILE":str(Path(td)/"index")}
        def git(*args,data=None):
            return subprocess.check_output(["git",*args],env=env,input=data,cwd=ROOT)
        git("read-tree",PARENT)
        git("add","-f","--",*(str((HERE/f).relative_to(ROOT)) for f in PATHS + (("supplement.py",) if supplemental else ())))
        tree=git("write-tree").decode().strip()
        commit=git("commit-tree",tree,"-p",PARENT,data=b"Wave 55 independent B1 Spark compute snapshot\n").decode().strip()
        archive=gzip.compress(git("archive",commit),mtime=0)
        if len(archive)>=2_500_000:
            raise ValueError("gzip exceeds snapshot budget")
        git("update-ref",ref,commit)
        receipt=dict(commit=commit,parent=PARENT,archive_gzip_bytes=len(archive))
        (HERE/"results"/("snapshot_supplement.json" if supplemental else "snapshot.json")).write_text(json.dumps(receipt,indent=2)+"\n")
        return receipt


if __name__=="__main__":
    import sys
    print(create(sys.argv[1], "--supplement" in sys.argv[2:]))
