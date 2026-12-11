"""Check whether coherent, committed result substitutions cross the full replay."""
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from target_audit import BASE, CUSTODY, HERE, TARGET, fixtures, run


CASES = {
    "rehashed_selected_Btot", "rehashed_lean_counts", "rehashed_gigalean_count",
    "m1_unpicked_contact", "m3_unpicked_frequency",
}


def audit():
    with TemporaryDirectory(prefix="holst_receipts_") as tmp:
        clone = Path(tmp)
        proc = run(["git","clone","--quiet","--single-branch","--revision",BASE,
                    str(HERE.parents[1]),tmp],HERE)
        assert proc.returncode==0,proc.stderr
        lane = clone/TARGET
        design = json.loads((lane/"design_gate.json").read_bytes())
        mirror = clone/design["mirror"]
        blobs = {p.name:p.read_bytes() for p in (lane/"results").glob("*.json")}
        docs = {name:json.loads(data) for name,data in blobs.items()}

        def commit(message):
            stage = run(["git","add",design["lane"],design["mirror"]],clone)
            assert stage.returncode==0,stage.stderr
            proc = run(["git","-c","user.name=Audit Fixture","-c","user.email=fixture@example.invalid",
                        "-c","commit.gpgsign=false","commit","-qm",message],clone)
            assert proc.returncode==0,proc.stderr

        records = {}
        for name, changes, regenerate in fixtures(docs,blobs):
            if name not in CASES:
                continue
            for rel,data in changes.items():
                (lane/"results"/rel).write_bytes(data)
            if regenerate:
                result = run([sys.executable,"-B","assemble.py"],lane)
                assert result.returncode==0,result.stderr
            for path in (lane/"results").glob("*.json"):
                (mirror/"results"/path.name).write_bytes(path.read_bytes())
            commit("Commit isolated fixture "+name)
            custody = run([sys.executable,"-B","-c",CUSTODY],lane)
            assemble = run([sys.executable,"-B","assemble.py","--check"],lane)
            complete = run([sys.executable,"-B","reproduce.py","--check"],lane)
            assert custody.returncode==assemble.returncode==0,(custody.stderr,assemble.stderr)
            assert complete.returncode!=0
            diagnostics = [line for line in complete.stderr.splitlines()
                           if "replay drift" in line or "pin" in line and "error" in line.lower()]
            failure = next((line.strip() for line in diagnostics if line.startswith("ValueError:")),None)
            if failure is None:
                failure = next(line.strip() for line in complete.stderr.splitlines() if line.startswith("ValueError:"))
            records[name] = {"custody":True,"assemble":True,"full_reproduce":False,"failure":failure}
            for copy in (lane,mirror):
                for rel,data in blobs.items():
                    (copy/"results"/rel).write_bytes(data)
            commit("Restore isolated fixture "+name)
        assert len(records)==len(CASES)
        return records


if __name__ == "__main__":
    print(json.dumps(audit(),sort_keys=True,indent=2))
