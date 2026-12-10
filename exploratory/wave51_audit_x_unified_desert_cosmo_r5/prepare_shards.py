"""Create immutable, independently transportable Spark snapshots for the cube."""
from itertools import product
import json
from pathlib import Path
import os
import subprocess
from tempfile import TemporaryDirectory

from probe_a import HERE, PIN, TARGET, read

SLIM = "1f63a926e7cb3d70c21635b74ee96f8847aefbf9"
INCLUDE = ("gauge_sweep.py","mv_state.py","mv_betas.py","coupled_flow.py","decay_audit.py",
           "input_parameters.json","coupled_spark.py")


def prepare(root):
    ev = read(root/TARGET/"results/evidence.json")
    stops = ev["rge"]
    boxes = stops["grids"]["3"]
    controls = stops["controls"]["degenerate_rQD1_cube"]
    rows = [{"ratio":r,"offsets":x["offsets"],"initial_masses_GeV":[x["M_D"],x["M_U"]]}
            for r, table in ((12,boxes),(1,controls)) for x in table]
    lookup = {(x["ratio"],tuple(x["offsets"])) for x in rows}
    want = {(12,o) for o in product(range(-3,4),repeat=3)} | {(1,o) for o in product((-3,0,3),repeat=3)}
    if lookup != want or len(rows)!=370:
        raise ValueError("Shooting seed grid does not cover the two required sets")

    lane = HERE.relative_to(root)
    snapshots = []
    for i in range(5):
        with TemporaryDirectory(prefix="w51-slim-index-") as path:
            env = os.environ | {"GIT_INDEX_FILE":str(Path(path)/"index")}

            def git(*args,body=None):
                return subprocess.check_output(["git",*args],cwd=root,env=env,input=body)

            git("read-tree",SLIM)
            git("add",*(str(lane/k) for k in INCLUDE))
            settings = json.dumps({"index":i+1,"seed_pin":PIN,"tasks":rows[i::5]},
                                  sort_keys=True,separators=(",",":")).encode()+b"\n"
            blob = git("hash-object","-w","--stdin",body=settings).decode().strip()
            git("update-index","--add","--cacheinfo",f"100644,{blob},{lane}/shard_input.json")
            tree = git("write-tree").decode().strip()
            sha = git("commit-tree",tree,"-p",SLIM,"-m",f"Coupled two-loop cube, stripe {i+1}").decode().strip()
            ref = f"compute/wave51-r5-independent-coupled-stripe-{i+1}"
            git("branch","-f",ref,sha)
            binary = git("archive","--format=tar",sha)
            gz = subprocess.check_output(["gzip","-n"],input=binary)
            snapshots.append({"stripe":i+1,"branch":ref,"snapshot":sha,"snapshot_gzip_bytes":len(gz)})
    return snapshots


if __name__ == "__main__":
    print(json.dumps(prepare(HERE.parents[1]),indent=2))
