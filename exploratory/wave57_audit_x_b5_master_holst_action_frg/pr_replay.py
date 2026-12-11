"""Fresh target checkout and independent replay of its Lean statement mutations."""
import ast
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

from formal import command
from target_audit import BASE, HERE, TARGET, run


def lean_at(lane):
    path = lane/"lean/Wave57B5MasterHolst.lean"
    source = path.read_text()
    declaration = re.compile(r"(?m)^(private )?theorem (\w+) ")
    decls = list(declaration.finditer(source))
    statements = ast.parse((lane/"lean_check.py").read_text()).body
    manifest = next(ast.literal_eval(node.value) for node in statements
                    if isinstance(node,ast.AnnAssign) and node.target.id=="MUTATIONS")
    public = [d.group(2) for d in decls if not d.group(1)]
    assert set(manifest) == set(public)
    lean = command()

    def invoke(text):
        return subprocess.run(lean,input=text,text=True,capture_output=True,timeout=45)

    axiom_query = "\n".join(f"#print axioms Wave57B5MasterHolst.{d.group(2)}" for d in decls)
    clean = invoke(source+"\n"+axiom_query+"\n")
    assert clean.returncode == 0 and not clean.stderr, clean.stdout
    diagnostics = clean.stdout.splitlines()
    assert len(diagnostics)==len(decls)
    assert all(line.endswith("does not depend on any axioms") for line in diagnostics)

    def mutate(index):
        match = decls[index]
        name = match.group(2)
        end = decls[index+1].start() if index+1 < len(decls) else source.index("end Wave57B5MasterHolst")
        header,proof = source[match.start():end].split(":= by",1)
        old,new = manifest[name]
        header += ":= by"
        assert header.count(old)==1, (name, old)
        changed = source[:match.start()]+header.replace(old,new)+proof
        result = invoke(changed+"\nend Wave57B5MasterHolst\n")
        diag = result.stdout+result.stderr
        assert result.returncode and "error:" in diag
        assert not any(msg in diag.lower() for msg in ("unexpected token","unknown identifier","unknown tactic"))
        return name

    with ThreadPoolExecutor(max_workers=4) as pool:
        killed = list(pool.map(mutate,[i for i,d in enumerate(decls) if not d.group(1)]))
    return {"theorems":len(public),"helpers":len(decls)-len(public),"mutations_killed":killed,
            "axiom_diagnostics":diagnostics,"source_sha256":sha256(path.read_bytes()).hexdigest()}


def audit():
    with TemporaryDirectory(prefix="holst_pr_") as tmp:
        result = run(["git","clone","--quiet","--single-branch","--revision",BASE,
                      str(HERE.parents[1]),tmp],HERE)
        assert result.returncode==0,result.stderr
        lane = Path(tmp)/TARGET
        head = run(["git","rev-parse","HEAD"],lane)
        assert head.stdout.strip()==BASE
        test = run(["pytest","-q","-W","error","-p","no:cacheprovider"],lane)
        replay = run([sys.executable,"-B","reproduce.py","--check"],lane)
        assert test.returncode==replay.returncode==0, (test.stderr,replay.stderr)
        return {"base":BASE,"direct_pytest":int(re.search(r"(\d+) passed",test.stdout)[1]),
                "replay_pytest":int(re.search(r"(\d+) passed",replay.stdout)[1]),
                "replay_exit":replay.returncode,
                "replay_summary":replay.stdout.splitlines()[-1],"independent_lean":lean_at(lane)}


if __name__ == "__main__":
    print(json.dumps(audit(),sort_keys=True,indent=2))
