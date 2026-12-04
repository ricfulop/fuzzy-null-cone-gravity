"""Test a fresh isolated archive of the pinned 16D source and export dual data.

The export adapter runs pinned code only inside that archive. The audit
verifier consumes the exported numbers, without importing the other branch.
"""
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile

PIN = "1ae4a9d0b55bedfc01f92500bf8a55a891b8b18b"
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
SOURCE = "exploratory/wave16_track16d_ikkt_d4_preflight"
LEAN = Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
HERE = Path(__file__).resolve().parent

ADAPTER = '''
from fractions import Fraction
import json
from pathlib import Path
from certify import certify_bound
from su2_bootstrap import SU2Bootstrap
from sun_invariant_bootstrap import InvariantBootstrap

p3 = json.loads(Path("results/p3_bootstrap.json").read_text())
p4 = json.loads(Path("results/p4_bracket.json").read_text())
cases = [(f"degree_{2*r['counts']['Dn']}", r,
          SU2Bootstrap(Fraction(r["omega2"]), L=8, n_extra=r["n_extra"]))
         for r in (p3["headline"], next(v for v in p3["levels"]
                                       if v["L"] == 8 and v["n_extra"] == 0))]
cases += [(f"mass_{r['omega2']}", r,
           SU2Bootstrap(Fraction(r["omega2"]), L=8, n_extra=1))
          for r in p3["omega_sensitivity"]]
cases += [("su3_radial", p4["rows"][0], InvariantBootstrap(3, D=12, use_gradient=False,
           use_u=False, scales=(8,4,1)))]
output = {}
for key, row, model in cases:
    lp = model.lp
    result = {}
    for sense in ("min", "max"):
        orig = row["certified"][sense]
        r = certify_bound(lp, model.target(), sense, eps=orig["eps"])
        scale = r["export_scale"]
        z = []
        active = iter(r["Z"])
        for name, size, _ in lp.psd:
            select = r["kept_rows"][name]
            full = [[Fraction(0) for j in range(size)] for i in range(size)]
            if select:
                small = next(active)
                for i, src_i in enumerate(select):
                    for j, src_j in enumerate(select):
                        full[src_i][src_j] = small[i][j]*scale[name][src_i]*scale[name][src_j]
            z.append([[str(x) for x in line] for line in full])
        result[sense] = dict(matrices=z, archived_endpoint=orig["bound_exact"],
                             replay_endpoint=str(r["bound"]), cpu_seconds=r["cpu_seconds"])
    psd = []
    for name, size, data in lp.psd:
        psd.append(dict(name=name, size=size, entries=[
            [i, j, {k: str(v) for k,v in c.items()}, str(const)]
            for (i,j),(c,const) in data.items()]))
    result["problem"] = dict(variables=len(lp.var_names),
                             labels=lp.var_names,
                             eqs=[({k:str(v) for k,v in c.items()},str(const)) for c,const in lp.eqs],
                             psd=psd, target={k:str(v) for k,v in model.target().items()})
    output[key] = result
print(json.dumps(output, indent=2, allow_nan=False))
'''


def run(args, cwd, expected=None):
    proc = subprocess.run(args, cwd=cwd, text=True, capture_output=True)
    joined = proc.stdout + proc.stderr
    if expected is not None and proc.returncode != expected:
        raise RuntimeError(f"{args}: {proc.returncode}\n{joined}")
    return proc.returncode, joined


def pytest_run(cwd):
    return run([sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v"], cwd)


def mutate(path, edit, cwd):
    source = path.read_bytes()
    data = json.loads(source)
    edit(data)
    path.write_text(json.dumps(data, allow_nan=False))
    try:
        rc, stdout = pytest_run(cwd)
    finally:
        path.write_bytes(source)
    return dict(exit=rc, failed_tests=re.findall(r"^FAILED (.+?) - ", stdout, flags=re.M),
                summary=stdout.splitlines()[-1])


def audit_archive():
    top = Path(run(["git", "rev-parse", "--show-toplevel"], HERE, 0)[1].strip())
    for revision in (PIN, BASE, "312f661", "47eb843"):
        run(["git", "merge-base", "--is-ancestor", "c3c4dca", revision], top, 1)
        run(["git", "merge-base", "--is-ancestor", BASE, revision], top, 0)
    parent = run(["git", "rev-parse", f"{PIN}^"], top, 0)[1].strip()
    with tempfile.TemporaryDirectory(prefix="x16d-scratch-db17dab4-clean-") as raw:
        tmp = Path(raw)
        archive = tmp/"source.tar"
        run(["git", "archive", "-o", str(archive), PIN, SOURCE], top, 0)
        run(["tar", "-xf", str(archive), "-C", str(tmp)], top, 0)
        cwd = tmp/SOURCE
        # The archive is immutable in git. The standalone copy runs the
        # author's archive-mode path check; real history was checked above.
        status, baseline = pytest_run(cwd)
        _, axioms = run([str(LEAN), "lean/D4Preflight.lean"], cwd, 0)
        edits = [
            ("p1_sign.json", "phase_spread_1e-2", lambda d: d["groups"][0].update(phase_spread_rad=0.01)),
            ("p2_anchor.json", "anchor_shift_0p1", lambda d: d.update(TrX1sq_over_N_hi=0.537)),
            ("mc_su3.json", "ess_below_gate", lambda d: d["observables"]["TrX1sq_over_N"].update(ess=99999)),
            ("mc_su3.json", "mean_outside_bracket", lambda d: d["observables"]["TrX1sq_over_N"].update(mean=9.0)),
            ("p4_bracket.json", "bounds_exclude_estimate", lambda d: d["best_certified_su3"].update(
                lower=2.0, upper=3.0)),
        ]
        mutated = {label: mutate(cwd/"results"/filename, edit, cwd)
                   for filename, label, edit in edits}
        # One read-only exposure of the diagonal basis scaling used in the
        # pinned algorithm. No numerical logic or matrix assembly is changed.
        path = cwd/"certify.py"
        code = path.read_text()
        attested = "blocks = []\n    for name, n, entries in lp.psd:"
        assert code.count(attested) == 1
        code = code.replace(attested, "blocks = []\n    exported = {}\n    for name, n, entries in lp.psd:")
        code = code.replace("        def sc(Mm):", "        exported[name] = Dk\n\n        def sc(Mm):")
        code = code.replace('        "Z": Zs,', '        "Z": Zs,\n        "export_scale": exported,')
        path.write_text(code)
        _, numerical = run([sys.executable, "-W", "error", "-c", ADAPTER], cwd, 0)
        data = json.loads(numerical)
    return dict(base=BASE, source=PIN, source_parent=parent, pytest_exit=status,
                pytest=baseline, axioms=axioms.splitlines(), lean_mutations=6, json_mutations=mutated), data
