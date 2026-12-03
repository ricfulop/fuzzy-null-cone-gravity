"""Compile frozen Lean inputs and independently exercise counterfactual statements."""

import argparse
import ast
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import re
import subprocess
import tempfile


DEFAULT_LEAN = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
V2_PATH = "lattice_v2/wave14_reverse_physics_lattice_v2.lean"
V1_PATH = "exploratory/wave12_reverse_physics_postulate_lattice/wave12_reverse_physics_lattice.lean"
AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
NEW_MUTATIONS = (
    ("cap_left_endpoint_false", "capVar 1 = 1 ∧ capVar 2 = 0 ∧ capVar 0 = 0",
     "capVar 1 = 2 ∧ capVar 2 = 0 ∧ capVar 0 = 0"),
    ("lifted_counterexample_replaced_with_feasible_point",
     "theorem lifted_farkas_excludes : ¬ lifted (0, 3)",
     "theorem lifted_farkas_excludes : ¬ lifted (0, 0)"),
    ("finite_bound_witness_at_zero_width",
     "theorem finite_bound_admits_nonzero_xi (ε : Rat) (hε : 0 < ε)",
     "theorem finite_bound_admits_nonzero_xi (ε : Rat) (hε : 0 ≤ ε)"),
)
LABEL_MUTATION = ("erase_monopole_to_purity_link",
                  "m3.spec.C0 = 0 ∧ m3.pure_corner = true",
                  "m3.spec.C0 = 0 ∧ m3.pure_corner = false")
V1_COUNTERMODELS = """
namespace Wave12ReversePhysics

def auditSpin : QGModel := { wBase_A with j_max := 7 }

theorem audit_spin_cap_is_an_extra_premise :
    Base4DQG auditSpin ∧ auditSpin.N_punc * auditSpin.a_min ≤ auditSpin.A_star ∧
    4 * auditSpin.pi_num * auditSpin.gamma_BI * auditSpin.G_N * auditSpin.hbar *
      auditSpin.k_BY = auditSpin.A_star ∧ 2 * auditSpin.j_max ≠ auditSpin.k_BY := by
  unfold Base4DQG auditSpin wBase_A mkWitnessModel
  decide

def auditStatic : QGModel := { wBase_A with pfaff_D := 4, pfaff_X0_odd := false }
def auditFreeK : QGModel := { wBase_A with k_BY := 1, alpha_prime := 576 }

theorem audit_static_labels_permit_nonzero_cubic :
    UnifiedClosure auditStatic ∧ auditStatic.pfaff_D = 4 ∧
    auditStatic.pfaff_X0_odd = false ∧ auditStatic.alpha_CS ≠ 0 := by
  unfold UnifiedClosure Base4DQG auditStatic wBase_A mkWitnessModel
  decide

theorem audit_k_by_varies_at_fixed_named_locks :
    UnifiedClosure auditFreeK ∧ auditFreeK.k_BY ≠ wBase_A.k_BY ∧
    auditFreeK.gamma_BI = wBase_A.gamma_BI ∧ auditFreeK.alpha_CS = wBase_A.alpha_CS ∧
    auditFreeK.k_dS = wBase_A.k_dS ∧ auditFreeK.k_cl = wBase_A.k_cl ∧
    auditFreeK.g_s = wBase_A.g_s ∧ auditFreeK.v_6 = wBase_A.v_6 ∧
    auditFreeK.M_s_sq = wBase_A.M_s_sq := by
  unfold UnifiedClosure Base4DQG auditFreeK wBase_A mkWitnessModel
  decide

end Wave12ReversePhysics
"""


def literal_assignment(path, name):
    assignments = [node for node in ast.parse(path.read_text()).body if isinstance(node, ast.Assign)]
    return ast.literal_eval(next(node.value for node in assignments
                                 if any(isinstance(target, ast.Name) and target.id == name
                                        for target in node.targets)))


def strip_comments(source):
    depth = 0
    tokens = re.split(r"(/-|-/|--[^\n]*|\n)", source)
    result = []
    for token in tokens:
        if token == "/-":
            depth += 1
        elif depth and token == "-/":
            depth -= 1
        elif token == "\n" or (not depth and not token.startswith("--")):
            result.append(token)
    return "".join(result)


def names_of_theorems(code):
    names, namespaces = [], []
    for keyword, name in re.findall(r"^\s*(theorem|namespace|end) +([\w'.]+)", code, re.M):
        if keyword == "namespace":
            namespaces.append(name)
        elif keyword == "end":
            if namespaces and name == namespaces[-1]:
                namespaces.pop()
        else:
            names.append(".".join([*namespaces, name]))
    return names


def invoke(lean, source, directory, name, check_names=()):
    target = directory / f"{name}.lean"
    extra = "".join(f"\n#print axioms {decl}" for decl in check_names)
    target.write_text(source + extra + "\n")
    proc = subprocess.run([str(lean), str(target)], cwd=directory, capture_output=True,
                          text=True, timeout=120)
    data = proc.stdout + proc.stderr
    checks = {}
    for decl, used in re.findall(r"'([^']+)' depends on axioms: \[([^\]]*)\]", data):
        checks[decl] = [name.strip() for name in used.split(",")]
    for decl in re.findall(r"'([^']+)' does not depend on any axioms", data):
        checks[decl] = []
    return {"returncode": proc.returncode, "warning_count": data.count(": warning:"),
            "error_count": data.count(": error:"), "first_error":
                next((line.split(": error: ", 1)[1] for line in data.splitlines()
                      if ": error: " in line), None),
            "axioms": checks, "axiom_union": sorted({a for used in checks.values() for a in used})}


def baseline(lean, path, directory, name):
    source = path.read_text()
    code = strip_comments(source)
    names = names_of_theorems(code)
    result = invoke(lean, source, directory, name, names)
    result.update(theorems=names, theorem_count=len(names),
                  source_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                  sorry_count=len(re.findall(r"\b(?:sorry|admit)\b", code)),
                  native_decide_count=len(re.findall(r"\bnative_decide\b", code)),
                  imports=re.findall(r"^\s*import (.+)$", code, re.M),
                  lean_uses_implicit_init=not bool(re.search(r"^prelude\b", code, re.M)))
    assert result["returncode"] == result["warning_count"] == result["sorry_count"] == 0, result
    assert names and len(result["axioms"]) >= len(names)
    assert set(names) <= set(result["axioms"])
    assert set(result["axiom_union"]) <= AXIOMS
    return result


def mutate(lean, source, directory, mutation):
    name, old, new = mutation
    assert source.count(old) == 1, name
    result = invoke(lean, source.replace(old, new), directory, name)
    return {"mutation": name, "original": old, "replacement": new,
            **{k: v for k, v in result.items() if k not in ("axioms", "axiom_union")}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gate", type=Path, required=True)
    parser.add_argument("--subjects", type=Path, required=True)
    parser.add_argument("--lean", type=Path, default=DEFAULT_LEAN)
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("lean_results.json"))
    args = parser.parse_args()
    v2 = args.gate / V2_PATH
    with tempfile.TemporaryDirectory(prefix="gate1_lean_") as tmp:
        directory = Path(tmp)
        v1 = args.subjects / V1_PATH
        result = {"lean": subprocess.check_output([str(args.lean), "--version"], text=True).strip(),
                  "v2": baseline(args.lean, v2, directory, "baseline_v2"),
                  "v1": baseline(args.lean, v1, directory, "baseline_v1")}
        counterexamples = invoke(args.lean, v1.read_text() + V1_COUNTERMODELS, directory,
                                 "countermodels_v1", names_of_theorems(V1_COUNTERMODELS))
        assert counterexamples["returncode"] == counterexamples["warning_count"] == 0, counterexamples
        result["v1_countermodels"] = {k: counterexamples["axioms"][k] for k in
                                      names_of_theorems(V1_COUNTERMODELS)}
        links = literal_assignment(args.gate / "lattice_v2/build_lattice_v2.py", "EDGES")
        targets = {"W14LatticeV2." + entry[3] for entry in links}
        result.update(link_count=len(links), distinct_link_targets=len(targets),
                      link_kinds=dict(Counter(entry[2] for entry in links)),
                      unproved_target_names=sorted(targets - set(result["v2"]["theorems"])),
                      links=[dict(zip(("source", "destination", "type", "theorem"), e)) for e in links])
        assert not result["unproved_target_names"]
        original = literal_assignment(args.gate / "test_wave14_gate1.py", "MUTATIONS")
        source = v2.read_text()
        with ThreadPoolExecutor(max_workers=3) as pool:
            mutations = list(pool.map(lambda m: mutate(args.lean, source, directory, m),
                                      [*original, *NEW_MUTATIONS]))
        result["reported_mutations"] = mutations[:len(original)]
        result["new_mutations"] = mutations[len(original):]
        label_source = source.replace("⟨so3Trunc, pullback, true⟩", "⟨so3Trunc, pullback, false⟩")
        result["label_weakening"] = mutate(args.lean, label_source, directory, LABEL_MUTATION)
        for mut in result["reported_mutations"] + result["new_mutations"]:
            assert mut["returncode"] != 0 and mut["error_count"], mut
        assert result["label_weakening"]["returncode"] == 0, result["label_weakening"]
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
