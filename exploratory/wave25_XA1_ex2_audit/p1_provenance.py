"""X-A1-Ex2 audit P1: provenance of the target (d8fe83d7, P1-P4 scope) plus hygiene at 6503cf13 (P5 scope).

Checks (git plumbing only, no target code runs):
  lineage   70cee3ff ancestor and c3c4dca/a0a5f68/417c8be non-ancestors of d8fe83d7 and 6503cf13
  pins      all 27 design_gate target.files_sha256 at d8fe83d7; no unpinned file in the target folder
  gate      target design_gate.json at d8fe83d7 byte-identical to the frozen Task-0 commit 169955e2
  inputs    the four vendored SM inputs equal the A1-loop intake pins and are byte-identical to the A1-loop lane copies
            (wave25_A_hgamma_dispersive_pilot at 962495af / 8471cb2f, located by blob search)
  json      every target JSON at both commits parses strictly (no duplicate keys, no NaN/Infinity)
  banned    the banned token (built from code points) absent from target files and both commit messages
  1238      no environment-map or launch-metadata keys in any target JSON (heuristic key scan)
Run: PYTHONDONTWRITEBYTECODE=1 uv run --isolated --no-project python p1_provenance.py
"""
import hashlib
import json
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
TOP = Path(subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=HERE, capture_output=True, text=True,
                          check=True).stdout.strip())
GATE = json.loads((HERE / "design_gate.json").read_text())
TP, TC, GC = GATE["target"]["path"], GATE["target"]["commit"], GATE["target"]["gate_commit"]
P5C = "6503cf13"
A1 = {"g2_g3_results.json": ("962495af", "exploratory/wave25_A_hgamma_dispersive_pilot/g2_g3_results.json"),
      "inputs/beta_g2_handoff.json": ("8471cb2f", "exploratory/wave25_A_hgamma_dispersive_pilot/inputs/beta_g2_handoff.json"),
      "inputs/sm_light_spectrum_v1.json": ("8471cb2f", "exploratory/wave25_A_hgamma_dispersive_pilot/inputs/sm_light_spectrum_v1.json"),
      "inputs/w_sector_v1.json": ("8471cb2f", "exploratory/wave25_A_hgamma_dispersive_pilot/inputs/w_sector_v1.json")}
BANNED = "".join(map(chr, (111, 114, 120)))
ENV_KEYS = {"env", "environ", "environment", "PATH", "HOME", "USER", "launch_metadata", "run_env", "env_vars"}


def git(*a, text=False):
    return subprocess.run(["git", *a], cwd=TOP, capture_output=True, check=True, text=text).stdout


def show(commit, path):
    return git("show", f"{commit}:{path}")


def files(commit):
    return [p[len(TP) + 1:] for p in git("ls-tree", "-r", "--full-tree", "--name-only", commit, TP, text=True).split()]


def strict(raw):
    def hook(pairs):
        keys = [k for k, _ in pairs]
        if len(keys) != len(set(keys)):
            raise ValueError("duplicate key")
        return dict(pairs)

    def bad(c):
        raise ValueError(f"non-finite {c}")
    return json.loads(raw.decode(), object_pairs_hook=hook, parse_constant=bad)


def keys_of(o, acc):
    if isinstance(o, dict):
        for k, v in o.items():
            acc.add(k)
            keys_of(v, acc)
    elif isinstance(o, list):
        for v in o:
            keys_of(v, acc)
    return acc


def main():
    anc = {}
    for c in (TC, P5C):
        anc[c] = {a: subprocess.run(["git", "merge-base", "--is-ancestor", a, c], cwd=TOP).returncode
                  for a in ("70cee3ff", "c3c4dca", "a0a5f68", "417c8be")}
    lineage_ok = all(v["70cee3ff"] == 0 and all(v[q] == 1 for q in ("c3c4dca", "a0a5f68", "417c8be"))
                     for v in anc.values())
    pins = GATE["target"]["files_sha256"]
    tfiles = files(TC)
    mism = sorted(f for f, h in pins.items() if hashlib.sha256(show(TC, f"{TP}/{f}")).hexdigest() != h)
    unpinned = sorted(set(tfiles) - set(pins))
    gate_same = show(TC, f"{TP}/design_gate.json") == show(GC, f"{TP}/design_gate.json")
    ref = GATE["a1_loop_intake_reference_sha256"]
    inputs = {}
    for name, (c, p) in A1.items():
        mine = hashlib.sha256(show(TC, f"{TP}/inputs/{Path(name).name}")).hexdigest()
        lane = hashlib.sha256(show(c, p)).hexdigest()
        inputs[name] = {"target_sha256": mine, "a1_loop_pin": ref[name], "a1_lane_copy": f"{c}:{p}",
                        "match_pin": mine == ref[name], "match_lane_copy": mine == lane}
    json_ok, banned_hits, env_hits = {}, [], []
    for c in (TC, P5C):
        for f in files(c):
            raw = show(c, f"{TP}/{f}")
            if BANNED.encode() in raw:
                banned_hits.append(f"{c}:{f}")
            if f.endswith(".json"):
                try:
                    d = strict(raw)
                    json_ok[f"{c}:{f}"] = True
                    hit = sorted(keys_of(d, set()) & ENV_KEYS)
                    if hit:
                        env_hits.append({f"{c}:{f}": hit})
                except ValueError as e:
                    json_ok[f"{c}:{f}"] = str(e)
        if BANNED in git("log", "-1", "--format=%B", c, text=True):
            banned_hits.append(f"{c}:commit_message")
    out = {"schema": "wave25_XA1_ex2_audit_p1_v1", "target_commit": TC, "p5_commit": P5C, "ancestry_rc": anc,
           "lineage_ok": lineage_ok, "pins_checked": len(pins), "pin_mismatches": mism, "unpinned_files": unpinned,
           "design_gate_byte_identical_to_169955e2": gate_same, "vendored_inputs": inputs,
           "strict_json_files": len(json_ok), "strict_json_failures": {k: v for k, v in json_ok.items() if v is not True},
           "banned_token_hits": banned_hits, "env_metadata_key_hits": env_hits}
    out["P1_pass"] = bool(lineage_ok and not mism and not unpinned and gate_same
                          and all(v["match_pin"] and v["match_lane_copy"] for v in inputs.values())
                          and not out["strict_json_failures"] and not banned_hits and not env_hits)
    (HERE / "p1_results.json").write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
