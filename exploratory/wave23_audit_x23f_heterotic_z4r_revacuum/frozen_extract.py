"""Extract the 15 frozen witness supports (data only) from X23D's outputs at 6030ce7.

Provenance: git object 6030ce743e0110a3a203144025da68faa69af79e,
paths exploratory/wave23_audit_x23d_heterotic_z4r_orbifold_preflight/outputs/{z4r_search,parity_search}.json.
Only the run records (support lists and example elements) are read; no code.
The frozen class W is the one listed in Track 23F's design_gate.json at 24abaf6
(4 Z4R runs 8, 10, 15, 19 and 11 parity runs 0, 1, 2, 4, 6, 7, 8, 10, 12, 13, 14).
"""
import hashlib
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
X23D = "6030ce743e0110a3a203144025da68faa69af79e"
DESIGN = "24abaf657b4597ff8bde1927139cf29df9217cde"
OUTP = "exploratory/wave23_audit_x23d_heterotic_z4r_orbifold_preflight/outputs/"
GATE = "exploratory/wave23_track23f_heterotic_z4r_revacuum/design_gate.json"
Z4R_RUNS = [8, 10, 15, 19]
PAR_RUNS = [0, 1, 2, 4, 6, 7, 8, 10, 12, 13, 14]


def git_blob(commit, path):
    top = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=HERE, capture_output=True,
                         text=True, check=True).stdout.strip()
    return subprocess.run(["git", "show", "%s:%s" % (commit, path)], cwd=top, capture_output=True,
                          check=True).stdout


def extract():
    out = {"source_commit": X23D, "design_gate_commit": DESIGN, "sources": {}, "witnesses": []}
    gate = json.loads(git_blob(DESIGN, GATE))
    gate_by_id = {w["id"]: w for w in gate["witnesses"]}
    for kind, fn, runs in (("z4r", "z4r_search.json", Z4R_RUNS), ("parity", "parity_search.json", PAR_RUNS)):
        blob = git_blob(X23D, OUTP + fn)
        out["sources"][fn] = hashlib.sha256(blob).hexdigest()
        d = json.loads(blob)
        recs = {r["run"]: r for r in d["runs"]}
        for r in runs:
            rec = recs[r]
            wid = "%s-%d" % (kind, r)
            g = gate_by_id[wid]
            assert sorted(g["support"]) == sorted(rec["support"]), wid
            assert list(g["element"]) == list(rec["example_element"]), wid
            assert rec["full_breaking_dflat"] is True
            out["witnesses"].append({"id": wid, "kind": kind, "run": r,
                                     "element": list(rec["example_element"]),
                                     "support": list(rec["support"])})
    return out


if __name__ == "__main__":
    o = extract()
    with open(os.path.join(HERE, "frozen_witnesses.json"), "w", encoding="utf-8") as fh:
        json.dump(o, fh, indent=1, allow_nan=False)
        fh.write("\n")
    print(len(o["witnesses"]), o["sources"])
    sys.exit(0)
