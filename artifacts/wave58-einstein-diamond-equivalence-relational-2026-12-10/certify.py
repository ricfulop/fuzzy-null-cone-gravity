"""Local Lean and read-only remote declaration verification."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory
from urllib.parse import urlencode

from common import HERE, digest, git
from verdict import DESIGN, parse, require

PIN_PATH = "exploratory/wave56_b2_edge_mode_lorentz/results/gigalean_pins.json"
ENDPOINT = "https://api.gigalean.org/api/v1/decls"
LEAN = "leanprover/lean4:v4.36.0"
MUTATIONS = {
    "clock_sign": ("(source,destination)", "(destination,source)", "clock_shift_balance"),
    "volume_weight": ("4*correction", "3*correction", "volume_compensation"),
    "cap_order": ("omega+q < k", "k < omega+q", "cap_excludes_observer_transition"),
    "trace_weight": ("4*component", "3*component", "tracefree_constant_shift"),
    "reversed_operator": ("embed (f (g x)) := by", "embed (g (f x)) := by", "faithful_composition"),
}


def lean_audit():
    launcher = shutil.which("lean") or str(Path.home() / ".elan/bin/lean")
    cmd = [launcher, "+"+LEAN]
    ver = subprocess.check_output(cmd + ["--version"], text=True).strip()
    require(ver.startswith("Lean (version 4.36.0,"), "wrong Lean version")
    cmd += ["-j1", "-DwarningAsError=true"]
    path = HERE / "lean/Wave58.lean"
    source = path.read_text()
    require(not re.search(r"\b(import|sorry|admit|axiom|unsafe|decide|native_decide)\b",
                          re.sub(r"(?m)--.*$", "", source)), "Lean unsafe or filler command")
    names = re.findall(r"(?m)^theorem (\w+) (?:\{[^\n]*\} )?\(", source)
    private = re.findall(r"(?m)^private theorem (\w+) \(", source)
    require(len(names) >= 24 and len(set(names)) == len(names), "universal Lean theorem census")
    assertions = set(re.findall(r"(?m)^#print axioms Wave58\.(\w+)$", source))
    require(assertions == set(names), "Lean kernel audit coverage")
    good = subprocess.check_output(cmd + [str(path)], stderr=subprocess.STDOUT, text=True)
    expected = {f"'Wave58.{name}' does not depend on any axioms" for name in names}
    require(set(good.splitlines()) == expected, "unexpected Lean kernel output")
    killed = []
    with TemporaryDirectory(prefix="wave58-lean-") as tmp:
        for name, (old, new, witness) in MUTATIONS.items():
            require(source.count(old) == 1, f"Lean mutant anchor {name}")
            changed = source.replace(old, new)
            declaration = re.search(rf"(?m)^theorem {witness}\b", changed)
            require(declaration is not None, f"missing Lean semantic witness {name}")
            start = changed[:declaration.start()].count("\n") + 1
            next_decl = re.search(r"(?m)^theorem ", changed[declaration.end():])
            end = (changed[:declaration.end()+next_decl.start()].count("\n") + 1
                   if next_decl else changed.count("\n")+1)
            target = Path(tmp) / (name + ".lean")
            target.write_text(changed)
            result = subprocess.run(cmd + [str(target)], text=True, stdout=subprocess.PIPE,
                                    stderr=subprocess.STDOUT, timeout=25)
            errors = [int(x) for x in re.findall(r":(\d+):\d+: error:", result.stdout)]
            require(result.returncode != 0 and any(start <= line < end for line in errors),
                    f"Lean semantic mutation survived at witness {name}")
            killed.append(name)
    return dict(version="4.36.0", imports=0, axioms=0, sorries=0, ground_decide=0,
                universal_theorems=names, helper_count=len(private), mutations_killed=killed)


def _serialize(doc):
    import json
    return json.dumps(doc, sort_keys=True, separators=(",", ":")).encode()


def checked_pins():
    pinned = parse(git("show", f"{DESIGN['baseline']}:{PIN_PATH}"))["records"]

    def fetch(pin):
        require(type(pin["axiom_count"]) is int and pin["axiom_count"] == 0
                and type(pin["sorry_count"]) is int and pin["sorry_count"] == 0,
                "baseline pin axioms or sorry")
        query = urlencode({key: pin[key] for key in ("repo", "path")})
        response = parse(subprocess.check_output([
            "curl", "-q", "--proto", "=https", "--request", "GET",
            "-fsS", "--retry", "2", "--max-time", "30", f"{ENDPOINT}?{query}",
        ]))
        records = [dict(kind=d["kind"], name=d["name"], line=d["line"],
                        signature_sha256=digest(d["signature"].encode())) for d in response["declarations"]]
        signed = digest(_serialize(records))
        require(_serialize(records) == _serialize(pin["declarations"])
                and len(records) == pin["declaration_count"]
                and signed == pin["declarations_sha256"], f"declaration digest drift {pin['path']}")
        require(response["head_sha"] == pin["head_sha"]
                and response["url"] == f"https://github.com/{pin['repo']}/blob/{pin['head_sha']}/{pin['path']}"
                and all(type(response[k]) is int and response[k] == 0 for k in ("axiom_count", "sorry_count"))
                and all(d["kind"] != "axiom" for d in records), f"pin identity or disclosure drift {pin['path']}")
        return dict(repo=pin["repo"], path=pin["path"], head=pin["head_sha"], read_only_url=response["url"],
                    count=len(records), sha256=signed, declarations=records, axioms=0, sorries=0)

    require(len(pinned) == 4, "pin count")
    with ThreadPoolExecutor(max_workers=4) as pool:
        records = list(pool.map(fetch, pinned))
    return dict(method="HTTPS GET", vbm_writes=0, declaration_count=sum(r["count"] for r in records),
                records=records)
