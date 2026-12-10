"""Assemble the W50-XCINF-EIKONAL evidence and reduce it with the frozen verdict.py.

Inputs (all committed): the decoded Spark payloads in results/spark/ with results/spark_ledger.json,
and the local results custody.json, static.json, report_numbers.json, p1_rebuild.json, p1_amd01.json,
p2_lit.json and repair_sets.json. W49's own committed files are read through `git show` at the audited
merge commit. No W49 module is imported.

Outputs:
  results/evidence.json          exactly the fields of design_gate.json["evidence_schema"]
  results/analysis_details.json  the reductions behind each field (report and figures read these)
  results/verdict.json           the frozen reducer's output, run in an isolated `python -I -B` child

Usage: python analysis.py            (write)
       python analysis.py --check    (recompute and byte-compare the three files)
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit_common as AC  # noqa: E402

D = AC.DESIGN
OUT_EVIDENCE = AC.RESULTS / "evidence.json"
OUT_DETAILS = AC.RESULTS / "analysis_details.json"
OUT_VERDICT = AC.RESULTS / "verdict.json"

CUSTODY_KEYS = tuple(D["evidence_schema"]["custody"])
KINDS = ("box", "boundary", "dense_e2", "dense_pw", "dense_pw_cross", "saddle", "species",
         "tp", "tp_junction", "v0_control", "variants", "ws")


def dumps(obj):
    return json.dumps(obj, indent=1, sort_keys=True, allow_nan=False) + "\n"


def _strip(d, key="details"):
    return {k: v for k, v in d.items() if k != key}


def live_forbidden_ancestors_absent():
    """Every forbidden commit must be absent from HEAD's history at the time of the check.

    `git merge-base --is-ancestor` exits 1 (not an ancestor) or 0 (ancestor); a commit whose object is
    not in the clone at all cannot be an ancestor of a non-shallow HEAD either.
    """
    if subprocess.run(["git", "-C", str(AC.REPO), "rev-parse", "--is-shallow-repository"],
                      capture_output=True, text=True).stdout.strip() != "false":
        return False
    for sha in D["forbidden_ancestors"]:
        p = subprocess.run(["git", "-C", str(AC.REPO), "merge-base", "--is-ancestor", sha, "HEAD"],
                           capture_output=True)
        if p.returncode == 1:
            continue
        present = subprocess.run(["git", "-C", str(AC.REPO), "cat-file", "-e", f"{sha}^{{commit}}"],
                                 capture_output=True).returncode == 0
        if p.returncode == 0 or present:
            return False
    return True


def spark_section(led):
    ledger = led["ledger"]
    rehash = {}
    for name, digest in ledger["sha256"].items():
        path = AC.SPARK / name
        rehash[name] = path.is_file() and sha256(path.read_bytes()).hexdigest() == digest
    identity = led["identity"]
    payload_ok = bool(
        led["payload_sha_ok"]
        and not led["problems"]
        and not ledger["task_errors"]
        and all(rehash.values())
        and all(identity.values())
        and set(ledger["sha256"]) == {f"{k}.json" for k in KINDS}
    )
    return {
        "host": ledger["host"],
        "arch": ledger["arch"],
        "paid_usd": ledger["paid_usd"],
        "max_workers": ledger["max_workers"],
        "peak_rss_sum_mb": ledger["peak_rss_sum_mb"],
        "mem_available_kib": ledger["mem_available_kib"],
        "payload_sha_ok": payload_ok,
        "omp_threads": ledger["omp_threads"],
        "openblas_threads": ledger["openblas_threads"],
    }, {"payload_rehash_ok": rehash, "identity": identity, "tasks": ledger["tasks"],
        "task_errors": len(ledger["task_errors"]), "raw_log_sha256": led["raw_log_sha256"]}


def build():
    custody = AC.local_json("custody.json")
    static = AC.local_json("static.json")
    rn = AC.local_json("report_numbers.json")
    reb = AC.local_json("p1_rebuild.json")
    amd = AC.local_json("p1_amd01.json")
    lit = AC.local_json("p2_lit.json")
    rs = AC.local_json("repair_sets.json")
    led = AC.local_json("spark_ledger.json")
    w49_e1 = AC.w49_json("results/e1.json")
    w49_e2 = AC.w49_json("results/e2.json")
    report_text = AC.git_bytes(f"{AC.W49_REL}/report.md").decode()

    # custody: the replay record, with the audit-side ancestry re-checked at the current HEAD
    live_ok = live_forbidden_ancestors_absent()
    cu = {k: custody[k] for k in CUSTODY_KEYS}
    cu["audit_forbidden_ancestors_absent"] = bool(custody["audit_forbidden_ancestors_absent"] and live_ok)

    # P1
    pw = AC.dense_pw_summary(AC.spark_rows("dense_pw"))
    pw_cross_ok, pw_cross_n = AC.dense_pw_cross_ok(AC.spark_rows("dense_pw_cross"))
    sp = AC.species_summary(AC.spark_rows("species"), w49_e1, report_text)
    p1 = {
        "rebuild": {k: reb["rebuild"][k] for k in D["evidence_schema"]["p1"]["rebuild"]},
        "c_hh_extracted_abs": reb["c_hh_extracted_abs"],
        "species_signs_ok": reb["species_signs_ok"],
        "dense_pw": _strip(pw),
        "amd01": {k: amd[k] for k in D["evidence_schema"]["p1"]["amd01"]},
        "species_horizon": _strip(sp),
    }

    # P2
    box = AC.box_summary(AC.spark_rows("box"))
    variants, v0, var_aux = AC.variants_summary(AC.spark_rows("variants"))
    v0_ok, v0_rel, v0_aux = AC.v0_control_summary(AC.spark_rows("v0_control"), w49_e2)
    bnd = AC.boundary_records(AC.spark_rows("boundary"))
    dense_ev, dense_aux = AC.dense_e2_summary(AC.spark_rows("dense_e2"))
    tp_ev, tp_aux = AC.tp_summary(AC.spark_rows("tp"), AC.spark_rows("tp_junction"))
    p2 = {
        "box": _strip(box),
        "regulator": {
            "v0_reproduces_w49": v0_ok,
            "v0_rel_max": v0_rel,
            "v0_min_delay_minus_err": v0["min_delay_minus_err"],
            "variants": variants,
        },
        "boundary": AC.boundary_evidence(bnd),
        "dense_e2": dense_ev,
        "tp": tp_ev,
        "lit": {"checked": lit["checked"], "matches_w49": lit["matches_w49"]},
    }

    # P3
    saddle_ev, saddle_aux = AC.saddle_summary(AC.spark_rows("saddle"))
    coupled_ev, coupled_aux = AC.coupled_summary(AC.spark_rows("ws"))
    p3 = {"saddle": saddle_ev, "coupled": coupled_ev, "pm_scope_max_ratio": dense_aux["pm_scope_max"]}

    spark, spark_aux = spark_section(led)
    evidence = {
        "custody": cu,
        "static": {"tautological_fields": static["tautological_fields"],
                   "proof_language_hits": static["proof_language_hits"]},
        "report_numbers": {"checked": rn["checked"], "mismatches": rn["mismatches"], "unsourced": rn["unsourced"]},
        "p1": p1,
        "p2": p2,
        "p3": p3,
        "repair_sets": {k: rs[k] for k in D["evidence_schema"]["repair_sets"]},
        "spark": spark,
    }

    dense_keep = {k: v for k, v in dense_aux.items() if k not in ("rows", "quad")}
    details = {
        "custody_live_forbidden_ancestors_absent_at_head": live_ok,
        "p1": {"dense_pw": pw["details"], "dense_pw_cross": {"identical": pw_cross_ok, "alphas": pw_cross_n},
               "species_horizon": sp["details"]},
        "p2": {
            "box": box["details"],
            "regulator": {"v0_on_variant_grid": v0, "variants_aux": var_aux, "v0_control_aux": v0_aux},
            "boundary": bnd,
            "dense_e2": dense_keep,
            "dense_e2_quadrature_checks": len(dense_aux["quad"]),
            "tp": tp_aux,
        },
        "p3": {"saddle": saddle_aux, "coupled": coupled_aux},
        "repair_sets": {"failed": rs["failed"], "inputs": rs["inputs"]},
        "spark": spark_aux,
    }
    return evidence, details


VERDICT_CHILD = '''import importlib.util, json, sys
spec = importlib.util.spec_from_file_location("w50_frozen_verdict", sys.argv[1])
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)
with open(sys.argv[2]) as fh:
    ev = json.load(fh)
print(json.dumps(mod.evaluate(ev), sort_keys=True))
'''


def reduce(evidence_bytes):
    """Run the frozen reducer on the evidence bytes in an isolated child (no site, no cwd on sys.path)."""
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        ev_path = Path(tmp) / "evidence.json"
        ev_path.write_bytes(evidence_bytes)
        p = subprocess.run([sys.executable, "-I", "-B", "-c", VERDICT_CHILD, str(AC.HERE / "verdict.py"), str(ev_path)],
                           capture_output=True, text=True, cwd=tmp)
    if p.returncode != 0:
        raise SystemExit("frozen verdict child failed: " + p.stderr[-2000:])
    out = json.loads(p.stdout)
    out["evidence_sha256"] = sha256(evidence_bytes).hexdigest()
    out["design_gate_sha256"] = sha256((AC.HERE / "design_gate.json").read_bytes()).hexdigest()
    out["verdict_py_sha256"] = sha256((AC.HERE / "verdict.py").read_bytes()).hexdigest()
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    evidence, details = build()
    ev_bytes = dumps(evidence).encode()
    det_bytes = dumps(details).encode()
    verdict = reduce(ev_bytes)
    ver_bytes = dumps(verdict).encode()
    if args.check:
        bad = [p.name for p, b in ((OUT_EVIDENCE, ev_bytes), (OUT_DETAILS, det_bytes), (OUT_VERDICT, ver_bytes))
               if not p.is_file() or p.read_bytes() != b]
        if bad:
            raise SystemExit("analysis --check: differs from committed " + ", ".join(bad))
        print("analysis --check ok:", verdict["verdict"])
        return
    OUT_EVIDENCE.write_bytes(ev_bytes)
    OUT_DETAILS.write_bytes(det_bytes)
    OUT_VERDICT.write_bytes(ver_bytes)
    print(json.dumps({k: verdict[k] for k in ("verdict", "invalid", "refute", "amend", "schema_errors")}, indent=1))


if __name__ == "__main__":
    main()
