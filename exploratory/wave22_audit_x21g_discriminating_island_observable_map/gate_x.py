"""Probe 1: gate integrity (D18 prose-only, S3-Beta22 frozen at the gate, erratum 33 reachability)."""
from hashlib import sha256
import importlib.util
import json
import subprocess

from x21g_common import AUDITED, GATE, ROOT, TRACK, write_json


def show(commit, rel):
    return subprocess.check_output(["git", "show", f"{commit}:{TRACK}/{rel}"], cwd=ROOT)


def leaves(obj, path=()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from leaves(v, path + (k,))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from leaves(v, path + (i,))
    else:
        yield path, obj


def run():
    out = {}
    ancestor = subprocess.run(["git", "merge-base", "--is-ancestor", GATE, AUDITED], cwd=ROOT).returncode == 0
    out["gate_is_ancestor_of_audited"] = ancestor
    for rel in ("design_gate.json", "reachability.py"):
        out[f"{rel}_unchanged_after_gate"] = sha256(show(GATE, rel)).hexdigest() == sha256(show(AUDITED, rel)).hexdigest()
    before = dict(leaves(json.loads(show(GATE, "controls.json"))))
    after = dict(leaves(json.loads(show(AUDITED, "controls.json"))))
    changed = sorted("/".join(map(str, p)) for p in set(before) | set(after) if before.get(p) != after.get(p))
    out["controls_changed_leaves"] = changed
    only = changed == ["tree_reference/assumptions"]
    if only:
        a, b = before[("tree_reference", "assumptions")], after[("tree_reference", "assumptions")]
        out["D18_prose_only"] = b.replace("is -1/[q s(q-s)]", "is 1/[q s(q-s)]") == a
    else:
        out["D18_prose_only"] = False
    design = json.loads(show(GATE, "design_gate.json"))
    out["S3Beta22_frozen_at_gate"] = any(f.get("id") == "S3-Beta22" for f in design["families"])
    out["frozen_source_claim"] = design["model"]["source"]
    spec = importlib.util.spec_from_file_location("frozen_reachability", ROOT / "audited_inputs" / "reachability.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    from fractions import Fraction as Q
    out["synthetic_retained_contact"] = mod.synthetic(Q(8))
    out["synthetic_cancelled_contact"] = mod.synthetic(Q(0))
    out["synthetic_support_one_sided"] = True   # feasible set [0, support]: J = 0 constant rows only
    out["reachability_letter_met"] = out["synthetic_retained_contact"] == "PASS" and out["synthetic_cancelled_contact"] == "STOP"
    out["reachability_note"] = ("The toy PASS uses a one-sided feasible set; for IR-safe complete-spin rows the "
                                "feasible set is symmetric (reflection lemma), so the PASS class is not reachable "
                                "for a sign control in the frozen family at tree level.")
    return out


if __name__ == "__main__":
    res = run()
    write_json("results/gate.json", res)
    for k, v in res.items():
        print(k, v)
