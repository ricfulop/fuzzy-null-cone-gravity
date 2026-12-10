"""Re-run the pinned upstream validator in child processes on controlled packets."""
from copy import deepcopy
from fractions import Fraction
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
BASE = "340f2f6bc5169b1c2772afa4fdf1d73e40c970ea"
REL = Path("exploratory/wave53_b5_regulator_dictionary")
MIRROR = Path("artifacts/wave53-b5-regulator-dictionary-2026-12-10")
ENV = os.environ | {
    "PYTHONDONTWRITEBYTECODE":"1", "PYTEST_DISABLE_PLUGIN_AUTOLOAD":"1",
    "ELAN_TOOLCHAIN":"leanprover/lean4:v4.36.0", "OPENBLAS_NUM_THREADS":"1",
    "OMP_NUM_THREADS":"1", "MPLCONFIGDIR":os.environ.get("MPLCONFIGDIR",""),
}
ENV["PATH"] = str(Path.home()/".elan/bin")+os.pathsep+ENV["PATH"]
if not ENV["MPLCONFIGDIR"]:
    del ENV["MPLCONFIGDIR"]


def read(path):
    return json.loads(path.read_text())


def write(path,value):
    path.write_text(json.dumps(value,sort_keys=True,allow_nan=False))


def child(cwd,*args):
    return subprocess.run([sys.executable,"-B",*args],cwd=cwd,env=ENV,
                          capture_output=True,text=True,timeout=180)


def checked(out):
    assert out.returncode==0, out.stdout+out.stderr
    return out.stdout


def canonical_hash(value):
    return sha256(json.dumps(value,sort_keys=True,separators=(",",":")).encode()).hexdigest()


def evaluate(lane, path, value):
    write(path,value)
    return json.loads(checked(child(lane,"verdict.py",str(path))))


def forge_declaration(packet,change):
    row = packet["gigalean_crossref"]["records"][0]
    target = next(d for d in row["declarations"] if d["kind"] in ("lemma","theorem"))
    old = target["name"]
    target.update(name="Fabricated_"+old, signature_sha256="f"*64)
    row["theorem_names"] = [(target["name"] if name==old else name) for name in row["theorem_names"]]
    if change:
        row["declarations_sha256"] = canonical_hash(row["declarations"])


def configure(t,p):
    a,b,c = (p[k] for k in ("pillar_b5a","pillar_b5b","lean_audit"))
    g = p["gigalean_crossref"]
    powers = b["counterexamples"]
    density = a["einstein_angular_density"]["eps_scan"]
    if t in ("L01","L02"):
        forge_declaration(p,t=="L02")
    elif t=="L03":
        row = density[-1]
        row["pade_lower_rational"] = str(Fraction(row["pade_lower_rational"])
                                         - (Fraction(row["pade_upper_rational"])
                                            - Fraction(row["pade_lower_rational"])))
    elif t=="L04":
        density[-1].update(pade_lower_rational="1/2",pade_upper_rational="1/2",
                           R1_exact=0.5,R1_exact_digits="0.5")
    elif t=="L05":
        powers["C1_dimensional"]["statement"] = "R3 and R4 have identical dimensions."
    elif t=="L06":
        powers["C2_opposite_flow_sign"]["witness_kH_shrinkage_factor"] = 1.0
    elif t=="L07":
        powers["C3_gauge_unification_failure"]["naive_gauge_spread_at_k_Amax"] = 6.0
    elif t=="L08":
        powers["C4_commutator_decay_inversion"]["total_swing_orders_of_magnitude_MZ_to_MU"] = 0.0
    elif t=="L09":
        c["source_sha256"] = "a"*64
    elif t=="L10":
        m = c["mutations"]
        old = next(iter(m))
        m["fabricated_theorem"] = m.pop(old)
    elif t=="L11":
        g["records"][-1]["own_local_status"] = "fabricated_status"
    elif t=="L12":
        g["corpus_stats_snapshot"]["total_repositories"] = 1
    else:
        raise ValueError(t)


DESCRIPTIONS = [
    "Forged declaration and theorem name with stale digest",
    "Forged declaration and theorem name with recomputed digest",
    "Perturb exact lower Pade bound within width tolerance",
    "Replace bracket and float with a collapsed enclosure centered on a false density",
    "Reverse C1 prose while keeping typed dimensions",
    "Replace C2 witness shrinkage by unity",
    "Replace C3 spread by a false value above the acceptance floor",
    "Set reported C4 swing to zero",
    "Replace Lean source digest by a well-formed false digest",
    "Replace one Lean mutation key by a fabricated theorem name",
    "Replace own-repository catalog status by fabricated metadata",
    "Replace corpus repository count by one",
]


def overlay(original, observed):
    if isinstance(original,dict) and isinstance(observed,dict):
        return {key:overlay(original[key],v) if key in original else v
                for key,v in observed.items()} | {k:v for k,v in original.items() if k not in observed}
    if isinstance(original,list) and isinstance(observed,list) and len(original)==len(observed):
        return [overlay(a,b) for a,b in zip(original,observed,strict=True)]
    return observed


def alternate(lane, temp, packet, independent, lean, live):
    # F1 angular numerical evidence, F2 scale evidence, F3 direct Lean and live
    # catalog evidence. Preserve historical external metadata not remeasured here.
    f1 = overlay(packet["pillar_b5a"], independent["A"])
    f2 = overlay(packet["pillar_b5b"], independent["B"])
    f3 = dict(
        lean_audit=packet["lean_audit"] | lean["upstream"],
        gigalean_crossref=packet["gigalean_crossref"] | dict(records=[r["record"] for r in live["rows"]]),
    )
    groups = {
        "F0": {}, "F1":{"pillar_b5a":f1}, "F2":{"pillar_b5b":f2}, "F3":f3,
        "F123":{"pillar_b5a":f1,"pillar_b5b":f2,**f3},
    }
    return {key:evaluate(lane,temp,packet | patch) for key,patch in groups.items()}


def audit(full_clone=False):
    independent,lean,live = (read(HERE/"results"/f"{k}.json") for k in ("independent","lean","live"))
    with TemporaryDirectory(prefix="w53-upstream-") as d:
        work = Path(d)
        original = REPO/REL
        log = {}
        if full_clone:
            # Advertise the pinned base only, even from a squash replay checkout.
            seed, clone = work/"seed", work/"base"
            subprocess.run(["git","init","--quiet","--bare",str(seed)],check=True)
            subprocess.run(["git","fetch","--quiet","--no-tags",str(REPO),BASE],
                           cwd=seed,check=True)
            subprocess.run(["git","update-ref","refs/heads/main","FETCH_HEAD"],cwd=seed,check=True)
            subprocess.run(["git","clone","--quiet","--no-local","--single-branch","--no-tags",
                            "--branch","main",str(seed),str(clone)],check=True)
            assert subprocess.check_output(["git","rev-parse","HEAD"],cwd=clone,text=True).strip()==BASE
            original = clone/REL
            assert all(sum(p.is_file() for p in root.rglob("*"))==28
                       for root in (original,clone/MIRROR))
            subprocess.run(["diff","-rq",str(original),str(clone/MIRROR)],check=True)
            log["base_pytest"] = checked(child(original,"-m","pytest","-W","error","-p","no:cacheprovider","-q")).splitlines()[-1]
            log["base_reproduce"] = checked(child(original,"reproduce.py","--check")).splitlines()[-1]
            log["mirror_files_each"] = 28
        sandbox = work/"gate"
        shutil.copytree(original,sandbox)
        for file in ("verdict.py","design_gate.json","tests/test_gate.py","gigalean_crossref.py"):
            assert (sandbox/file).read_bytes() == subprocess.check_output(
                ["git","show",f"{BASE}:{REL/file}"],cwd=REPO)
        registered = {}
        for i in range(1,19):
            code = f"T{i:02}"
            result = child(sandbox,"-m","pytest","-q","-W","error","-p","no:cacheprovider",
                           f"tests/test_gate.py::test_registered_tamper_vectors_rejected[{code}]")
            assert "1 passed" in checked(result)
            registered[code] = "REJECTED"
        packets = sandbox/"results"
        packet = read(packets/"regulator_dictionary_packet.json")
        gl_path = packets/"gigalean_crossref.json"
        proof_path = packets/"lean_audit.json"
        gl_original = gl_path.read_bytes()
        proof_original = proof_path.read_bytes()
        gate_path = work/"packet.json"
        controls = dict(packet=evaluate(sandbox,gate_path,packet),
                        crossref=checked(child(sandbox,"gigalean_crossref.py","--check","--repo",str(REPO))).strip())
        tamper = {}
        for i,description in enumerate(DESCRIPTIONS,1):
            name = f"L{i:02}"
            altered = deepcopy(packet)
            configure(name,altered)
            outcome = dict(description=description, packet=evaluate(sandbox,gate_path,altered))
            if i in (1,2,11,12):
                write(gl_path,altered["gigalean_crossref"])
                result = child(sandbox,"gigalean_crossref.py","--check","--repo",str(REPO))
                outcome["crossref"] = "ACCEPTED" if result.returncode==0 else result.stderr.splitlines()[-1]
                gl_path.write_bytes(gl_original)
            if i in (9,10):
                write(proof_path,altered["lean_audit"])
                result = child(sandbox,"lean_certificate.py","--check")
                outcome["lean_sidecar_check"] = ("ACCEPTED" if result.returncode==0
                                                  else result.stderr.splitlines()[-1])
                proof_path.write_bytes(proof_original)
            tamper[name] = outcome
        counterfactuals = alternate(sandbox,gate_path,packet,independent,lean,live)
    return dict(custody=log, controls=controls, registered=registered,
                fresh=tamper, counterfactuals=counterfactuals)


if __name__ == "__main__":
    print(json.dumps(audit(full_clone="--fresh" in sys.argv),sort_keys=True,indent=2))
