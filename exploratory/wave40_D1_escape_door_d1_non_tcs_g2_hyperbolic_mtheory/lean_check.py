"""Compile the Init certificate and reject live false statements with Lake."""

import json
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parent
MUTATIONS = {
    "condensate_period": ("2145 *", "2144 *"),
    "instanton_common_phase": ("1068*j", "1067*j"),
    "stationary_energy": ("3*a-w+t :=", "3*a-w-t :="),
    "stationary_hessian": ("81*a-45*t :=", "81*a+45*t :="),
    "strict_volume_window": ("9*a < 7*w", "8*a < 7*w"),
    "joyce_resolved_betti": ("= 43", "= 42"),
    "weyl_dimension": ("= 48", "= 45"),
    "wilson_centralizer": ("= 12", "= 13"),
    "dark_branch_cap": ("4851*2500", "4850*2500"),
    "species_plane_slope_twice": ("= 77", "= 99"),
    "pure_curvature_radius_power": ("= 33", "= 30"),
    "exact_cap_ricci": ("= -42", "= -40"),
}


def audit():
    source = (ROOT/"Certificate.lean").read_text()
    assert re.findall(r"^import (.+)$",source,re.M)==["Init"]
    assert not re.search(r"\b(sorry|axiom|admit|native_decide)\b",source)
    declarations = list(re.finditer(r"^theorem (\w+)",source,re.M))
    location = {entry[1]:(entry.start(), declarations[i+1].start() if i+1<len(declarations) else len(source))
                for i,entry in enumerate(declarations)}
    lake_default = Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lake"
    lake = os.environ.get("W40_LAKE", str(lake_default) if lake_default.is_file() else "lake")
    env = dict(os.environ, LEAN_NUM_THREADS="1")
    build_version = subprocess.check_output([lake,"--version"],text=True,env=env)
    assert "Lean version 4.36.0)" in build_version, build_version
    with TemporaryDirectory(prefix="d1-lean-") as tmp:
        project = Path(tmp)
        (project/"lakefile.toml").write_text('name = "d1_certificate"\ndefaultTargets = ["Certificate"]\n[[lean_lib]]\nname = "Certificate"\n')
        (project/"lean-toolchain").write_text("leanprover/lean4:v4.36.0\n")
        cert = project/"Certificate.lean"

        def build(code):
            cert.write_text(code)
            return subprocess.run([lake,"build"],cwd=project,env=env,text=True,
                                  stdout=subprocess.PIPE,stderr=subprocess.STDOUT,check=False)

        build_result = build(source)
        assert build_result.returncode==0 and "warning:" not in build_result.stdout, build_result.stdout
        killed = []
        for name,(old,new) in MUTATIONS.items():
            start,end = location[name]
            fragment = source[start:end]
            assert fragment.count(old)==1, name
            failure = build(source[:start]+fragment.replace(old,new)+source[end:])
            first = 1+source[:start].count("\n")
            last = source[:end].count("\n")
            errors = re.findall(r"error:.*?Certificate\.lean:(\d+):\d+: (.+)",failure.stdout)
            assert failure.returncode and len(errors)==1, (name,failure.stdout)
            line,message = errors[0]
            assert first<=int(line)<=last and ("omega" in message or "decide" in message), (name,failure.stdout)
            killed.append(name)
        restored = build(source)
        assert restored.returncode==0 and "warning:" not in restored.stdout, restored.stdout
    return {"lean":"4.36.0","only_import":"Init","theorem_count":len(declarations),
            "theorems":list(location),"live_mutations_killed":len(killed),"mutation_targets":killed,
            "restored_build_clean":True}


if __name__=="__main__":
    json.dump(audit(),sys.stdout,allow_nan=False,indent=2,sort_keys=True)
    print()
