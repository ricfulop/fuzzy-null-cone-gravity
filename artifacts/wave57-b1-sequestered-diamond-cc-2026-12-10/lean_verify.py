"""Use the pinned Lean version and challenge each unchanged proof."""
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"lean/Wave57B1SequesteredCC.lean"
MUTANTS = {
    "global_shift": ("(m+v*c)", "(m+c)"),
    "signed_shift": ("(d+q)", "(d+p)"),
    "flux_term_common": ("(c+flux)", "c"),
    "shift_composes": ("((m+v*c)+v*d)", "(m+v*c)"),
    "weighted_shift": ("(p+q)*c", "p*c"),
    "constant_background": ("(p+q)*r", "p*r"),
    "weighted_lower_bound": (" ≤ moment", " < moment"),
    "weighted_upper_bound": (" ≤ (p+q)*hi", " < (p+q)*hi"),
    "phase_early": ("+q*j", "+p*j"),
    "phase_late": ("+p*j", "+q*j"),
    "phase_jump_preserved": ("(p+q)*j", "p*j"),
    "phase_late_monotone": ("p*j ≤ q*j", "p*j < q*j"),
    "phase_late_absent": ("= q*(old+j)", "= q*old"),
    "phase_volume_bound": ("p*j ≤", "p*j <"),
    "multiple_eight_convolution": ("= 8*(a*c+b*d)", "= 7*(a*c+b*d)"),
    "multiple_eight_signed": ("(8*q)", "(7*q)"),
    "congruence_eight_quotient": ("r+8*q", "r+7*q"),
    "triality_projected_product": ("= 3*(a*b)", "= 2*(a*b)"),
    "triality_projected_sum": ("= 3*(a+b)", "= 2*(a+b)"),
    "triality_fixed_remainder": ("(3*n) f 0", "(3*n) 0 0"),
    "combined_period": ("= 3*(8*n)", "= 3*(7*n)"),
    "covariance_psd": (" ≤ (u*u", " < (u*u"),
    "covariance_first_factor_bound": (" ≤ gram", " < gram"),
    "covariance_row_swap": ("= gram c d a b x y", "= gram d c a b x y"),
    "covariance_row_sign": ("= gram b a d c y x", "= gram b a d c x y"),
    "covariance_null": ("→ c*x=d*y →", "→"),
}


def run():
    exe = os.environ.get("LEAN_BIN") or shutil.which("lean")
    if exe is None:
        exe = str(Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
    version = subprocess.check_output([exe,"--version"],text=True)
    assert re.search(r"\bversion 4\.36\.0\b",version)
    src = SOURCE.read_text()
    assert not re.search(r"(?m)^\s*import\b|\b(sorry|admit|axiom|native_decide)\b",src)
    pattern = re.compile(r"(?m)^theorem (\w+) : (∀ [\s\S]+?) := by$")
    declarations = list(pattern.finditer(src))
    assert {m[1] for m in declarations} == set(MUTANTS)
    def lean(path):
        return subprocess.run([exe,"-j1","-DwarningAsError=true",str(path)],
                              text=True,capture_output=True)
    compiled = lean(SOURCE)
    assert not (compiled.returncode or compiled.stdout or compiled.stderr), compiled.stdout
    records = []
    with TemporaryDirectory(prefix=".lean-check-",dir=ROOT) as temp:
        file = Path(temp)/"Probe.lean"
        file.write_text(src+"\n"+"\n".join("#print axioms Wave57B1."+m[1] for m in declarations))
        result = lean(file)
        assert result.returncode == 0 and not result.stderr, result.stdout
        lines = result.stdout.splitlines()
        assert len(lines) == len(declarations) and all("does not depend on any axioms" in line for line in lines)
        for m in declarations:
            old,new = MUTANTS[m[1]]
            assert old in m[2]
            mutant = m[2].replace(old,new,1)
            file.write_text(src[:m.start(2)]+mutant+src[m.end(2):])
            failed = lean(file)
            first_line = src[:m.start()].count("\n")+1
            next_theorem = src.find("\ntheorem ",m.end())
            last_line = src[:next_theorem].count("\n")+1 if next_theorem != -1 else src.count("\n")+1
            errors = [int(n) for n in re.findall(r"Probe\.lean:(\d+):\d+: error",failed.stdout)]
            assert failed.returncode != 0 and any(first_line <= n <= last_line for n in errors), (m[1],failed.stdout)
            records.append({"theorem":m[1],"replace":old,"with":new,"killed":True})
    return {"version":"4.36.0","theorems":len(declarations),"axioms":0,"warnings":0,
            "imports":0,"sorries":0,"mutations":len(records),"killed":len(records),
            "axiom_output":lines,"records":records}


if __name__ == "__main__":
    print(json.dumps(run(),indent=2))
