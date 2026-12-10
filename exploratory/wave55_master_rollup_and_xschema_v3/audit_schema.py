"""Execute Level-7 fixtures against a disposable copy of the pinned verifier."""

import argparse
from copy import deepcopy
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
BASE = "394f6a2742ebc0e2dd08cf0f27d214cb95a1a30c"
UPSTREAM = Path("exploratory/wave53_hardening_schema_v5_r3")
ENV = os.environ | {
    "PATH": os.pathsep.join((str(Path.home() / ".elan/bin"), os.environ.get("PATH", ""))),
    "PYTHONDONTWRITEBYTECODE": "1",
}


def run(args, cwd):
    return subprocess.run(
        args, cwd=cwd, env=ENV, check=True, capture_output=True, text=True, timeout=900,
    ).stdout


def clone_base(repo, destination):
    branch = run(["git", "branch", "--show-current"], repo).strip()
    # A detached consumer can clone the single HEAD branch.
    args = ["--branch", branch] if branch else []
    run(["git", "clone", "--quiet", "--single-branch", "--no-tags", *args,
         repo.as_uri(), str(destination)], repo)
    run(["git", "checkout", "--quiet", "--detach", BASE], destination)
    excluded = json.loads((destination / UPSTREAM / "design_gate.json").read_bytes())["forbidden_ancestors"]
    ancestors = run(["git", "rev-list", "HEAD"], destination).splitlines()
    absent = {}
    for sha in excluded:
        probe = subprocess.run(["git", "cat-file", "-e", f"{sha}^{{commit}}"], cwd=destination,
                               capture_output=True)
        absent[sha] = {"object_absent": probe.returncode != 0, "unreachable": sha not in ancestors}
    if any(not all(check.values()) for check in absent.values()):
        raise ValueError("excluded historical object was transported or reachable")
    return absent


def fixtures(repo):
    target = repo / UPSTREAM
    sys.path.insert(0, str(target))
    import verdict as v
    import schema_v5_verifier_v3 as upstream

    def saved(name):
        return json.loads((target / "results" / name).read_bytes())

    source_path = target / "lean/Wave53SchemaV5R3.lean"
    source = source_path.read_bytes()
    record = saved("wave53_record.json")
    saved_audit = saved("schema_v5_r3_audit.json")
    pin_raw = (target / "results/gigalean_pins_v5.json").read_bytes()
    pins = v.parse(pin_raw)
    card = saved("toe_parameter_card_v5.json")
    fig = saved("figure_data.json")
    transport = upstream._read_pr103_transport(repo)
    sources = v.read_sources(repo)
    b4 = {name: v.parse(v.read_pinned_blob(repo, "pr107_pr109_pins", f"pr107_{name}"))
          for name in ("b4a", "b4b", "b4c")}
    bundle_args = dict(card=card, gigalean=pins, gigalean_bytes=pin_raw,
                       figure_data=fig, lean_audit=record["lean_certificate"],
                       lean_source_bytes=source, record=record, **b4)
    rows = []

    def row(label, surface, observed, expected, detail, *, gap=False):
        match = observed == expected
        outcome = "holds" if match else "binding_gap" if gap else (
            "wrong_acceptance" if observed == v.SCHEMA_PASS else "wrong_rejection"
        )
        rows.append(dict(id=f"L7-{len(rows) + 1:02d}", fixture=label, surface=surface,
                         observed=observed, expected=expected, outcome=outcome, detail=detail))

    def cli(raw, lean_path=source_path):
        file.write_bytes(raw)
        return json.loads(run([sys.executable, "-B", str(target / "verdict.py"), str(file),
                               "--lean-source", str(lean_path)], target))

    def run_cli(label, raw, expected, *, detail="", lean_path=source_path, gap=False):
        obs = cli(raw, lean_path)
        reasons = obs["schema_errors"] or obs["obstructions"] or obs["incomplete"]
        # Keep temporary machine paths and the upstream platform field name out of the record.
        reason = " | ".join(reasons).replace(str(lean_path), lean_path.name)
        row(label, "record CLI", obs["verdict"], expected,
            " ".join(filter(None, (detail, reason))), gap=gap)

    def edit(path, value):
        doc = deepcopy(record)
        item = doc
        for key in path[:-1]:
            item = item[key]
        item[path[-1]] = value
        return json.dumps(doc).encode()

    def bundle(label, expected, detail="", *, gap=False, **updates):
        obs = v.evaluate_schema_v5_r3(sources, transport, **(bundle_args | updates))
        row(label, "full bundle API", obs["verdict"], expected,
            " ".join(filter(None, (detail, obs.get("reason", "")))), gap=gap)

    with TemporaryDirectory(prefix="w55-l7-") as tmp:
        root = Path(tmp)
        file = root / "record.json"
        raw = json.dumps(record).encode()
        passed, invalid = v.SCHEMA_PASS, v.SCHEMA_REJECT
        if cli(raw)["verdict"] != passed:
            raise ValueError("clean record control failed")
        if v.evaluate_schema_v5_r3(sources, transport, **bundle_args)["verdict"] != passed:
            raise ValueError("clean full bundle control failed")
        run_cli("escaped duplicate revision key", raw.replace(b'"schema_revision": 3',
                br'"schema_revis\u0069on": 2, "schema_revision": 3'), invalid)
        for literal in (b"NaN", b"Infinity", b"1e10000", b"-1e-10000", b"5e-324"):
            mutated = raw.replace(b'"ward_u1_max": 0.0', b'"ward_u1_max": ' + literal)
            assert mutated != raw
            expected = invalid if literal != b"5e-324" else passed
            run_cli("raw Ward residual " + literal.decode(), mutated, expected,
                    detail="A nonzero negative decimal underflows to IEEE-754 zero. This is a gap for exact-decimal consumers."
                    if literal.startswith(b"-") else "", gap=literal.startswith(b"-"))
        run_cli("Cyrillic lookalike in a sector identifier",
                edit(("pillar_B4c", "sectors"), ["hhhhhh", "hhhh_gg", "hhhh_psipsi\u0430"]),
                "PARTIAL_R3")
        for label, transform in (("upper-case", str.upper), ("prefixed", lambda x: "sha256:" + x)):
            key = ("lean_certificate", "source_sha256")
            run_cli(f"{label} Lean digest", edit(key, transform(record[key[0]][key[1]])), invalid)
        outside = root / "same-bytes.lean"
        outside.write_bytes(source)
        alias = root / "Le\u0301an.lean"
        alias.symlink_to(outside)
        run_cli("explicit decomposed Unicode symlink alias", raw, passed, lean_path=alias,
                detail="Caller-selected Lean path. Bytes and live compilation remain bound; this is not a pinned Git path.")
        child = root / "child"
        child.mkdir()
        run_cli("explicit parent path with unchanged bytes", raw, passed, lean_path=child / ".." / outside.name,
                detail="Caller-selected path with matching bytes; check the Git path separately.")
        pinned = next(iter(v.DESIGN["sources"].values()))
        path = Path(pinned["path"])
        relative = path.parent / ".." / path.parent.name / path.name
        check = subprocess.run(["git", "show", f"{pinned['commit']}:{relative}"], cwd=repo, capture_output=True)
        row("parent segment inside Git blob selector", "pinned Git plumbing",
            "rejected" if check.returncode else "resolved", "rejected",
            "A literal tree lookup by object and path does not traverse the filesystem.")
        edited = source.replace(b"by decide", b"by simp  ", 1)
        assert len(edited) == len(source) and edited != source
        outside.write_bytes(edited)
        run_cli("same-length Lean edit with stale digest", raw, invalid, lean_path=outside)
        cert = deepcopy(record["lean_certificate"])
        name, entry = next(iter(cert["mutations"].items()))
        old = f'theorem {name} : {entry["original"]} = true'.encode()
        edited = source.replace(old, f"theorem {name} : true = true".encode(), 1)
        assert edited != source
        edited += f"\n-- #print axioms {name}\n".encode()
        cert["mutations"][name]["original"] = "true"
        cert["source_sha256"] = sha256(edited).hexdigest()
        altered_record = deepcopy(record)
        altered_record["lean_certificate"] = cert
        bundle("substitute an unrelated but valid Lean theorem and rebind both ledgers", invalid,
               f"{name} now certifies true = true. Its supplied semantic mutation still fails live.",
               lean_audit=cert, lean_source_bytes=edited, record=altered_record)
        run_cli("record schema revision drift", edit(("schema_revision",), 2), invalid)
        bundle("missing pin ledger with role head claims still present", invalid,
               "The v3 record still asserts all twelve verified pins.", gigalean=None, gigalean_bytes=None)
        changed_card = deepcopy(card)
        changed_card["gigalean_v5_summary"]["pins_file_sha256"] = "0123456789abcdef" * 4
        bundle("unbound card pin digest with omitted ledger", invalid,
               "The v3 card still claims an evidence hash.", card=changed_card,
               gigalean=None, gigalean_bytes=None)
        over = b"2.0000000000000001"
        for idx, literal in enumerate((b"1.9999999999999999", b"2.0", over)):
            # Replace the raw record spelling so the upstream parser sees the exact input text.
            old_slope = repr(record["pillar_B4c"]["multi_regge_max_slope"]).encode()
            mutated = raw.replace(b'"multi_regge_max_slope": ' + old_slope,
                                  b'"multi_regge_max_slope": ' + literal)
            assert mutated != raw
            expected = passed if idx == 0 else "OBSTRUCTED"
            run_cli("strict decimal Regge ceiling " + literal.decode(), mutated, expected,
                    detail=f"Binary64 gives {float(literal)!r}; the ceiling in the reducer is exclusive.",
                    gap=idx == 0)
        for sign in (-1, 1):
            cut = upstream.DESIGN["tolerances"]["b4a_unified_cross_driver_max"]
            value = cut + sign * 1e-16
            run_cli(f"BLAS residual threshold plus {sign:+d}e-16",
                    edit(("pillar_B4a", "unified_max_evr_vs_evx"), value),
                    passed if sign < 0 else "OBSTRUCTED")
        cut = upstream.DESIGN["tolerances"]["b4a_unified_cross_driver_max"]
        run_cli("binary64 predecessor at the BLAS residual threshold",
                edit(("pillar_B4a", "unified_max_evr_vs_evx"), math.nextafter(cut, 0)), passed)

        archive = v.parse(v.read_pinned_blob(repo, "pr107_pr109_pins", "pr109_counterfactuals"))
        other = upstream.build_upgraded_record(
            repo, source="pr109", lean_audit=record["lean_certificate"],
            gl_summary=saved_audit["gigalean_summary"], figures=record["figures"],
        )
        counterfactuals = {}
        for name, case in archive["cases"].items():
            candidate = deepcopy(record)
            for digit in case["independent_pillars"]:
                key = "pillar_B4" + "abc"[int(digit) - 1]
                candidate[key] = other[key]
            heads = case["strict_live_heads"]
            hardening = candidate["pillar_H"]
            hardening.update(gigalean_pins_verified=heads,
                             gigalean_advanced_heads_preserved=heads - hardening["gigalean_exact_heads"])
            outcome = cli(json.dumps(candidate).encode())["verdict"]
            bound = v.evaluate_schema_v5_r3(sources, transport, **(bundle_args | {"record": candidate}))
            expected = passed if heads == 12 else "PARTIAL_R3"
            counterfactuals[name] = dict(pillars=case["independent_pillars"], credited_heads=heads,
                                         expected_record=expected, record=outcome,
                                         pinned_pr107_bundle=bound["verdict"],
                                         bundle_reason=bound.get("reason"))
            if name in ("F0", "F1", "F2", "F3", "F123"):
                row(f"{name} strict-live-head counterfactual", "record CLI", outcome, expected,
                    f"{heads} credited heads. The pinned PR 107 bundle returns {bound['verdict']}.")
        row("F123 signature-content mixed record", "record CLI",
            counterfactuals["F123_signature_content_only"]["record"], invalid,
            "Independent PR 109 B4a/b/c under PR 107 custody. Full bundle rejects the same record.")

    return rows, counterfactuals


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixtures-only", action="store_true")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    repo = HERE.parents[1]
    with TemporaryDirectory(prefix="w55-replay-") as dirname:
        clone = Path(dirname) / "repo"
        custody = clone_base(repo, clone)
        target = clone / UPSTREAM
        rows = {}
        if not args.fixtures_only:
            upstream_steps(target, rows)
        fixture_process = [sys.executable, "-B", "-c",
                           "import sys,json; from pathlib import Path; from audit_schema import fixtures;"
                           " print(json.dumps(fixtures(Path(sys.argv[1]))))", str(clone)]
        fixtures_rows, counterfactuals = json.loads(run(fixture_process, HERE))
        rows.update(fixtures=fixtures_rows, counterfactuals=counterfactuals, clean_clone_custody=custody)
        args.output.write_text(json.dumps(rows, indent=2, sort_keys=True) + "\n")


def upstream_steps(target, rows):
    offline = run([sys.executable, "-B", "reproduce.py", "--check"], target)
    matrix_line = next(line for line in offline.splitlines()
                       if "portable verification PASSED" in line)
    audit = json.loads((target / "results/schema_v5_r3_audit.json").read_bytes())
    clean = audit["clean_physics_verification"]
    lean = json.loads((target / "results/lean_audit.json").read_bytes())
    match = re.search(r"(\d+) passed", offline)
    if not match:
        raise ValueError("upstream pytest count unavailable")
    matrix = audit["rejection_matrix"]
    rows["replay"] = {
        "l6_rejections": matrix["level6_hostile_rejected"],
        "l6_permitted_spellings": matrix["level6_spelling_contracts_verified"],
        "l5_rejections": matrix["level5_rejected"], "l4_rejections": matrix["level4_rejected"],
        "g02_rejections": matrix["g02_rejected"], "g02f_rejections": matrix["g02f_rejected"],
        "pr103_rejections": matrix["pr103_tampers_rejected"],
        "clean_payloads": sum(clean[key] == "SCHEMA_V5_R3_VERIFIED"
                              for key in ("pr107_b4_verdict", "pr109_b4_verdict")),
        "upstream_tests": int(match.group(1)),
        "upstream_theorems": lean["theorems"], "upstream_mutations_killed": lean["semantic_mutations_killed"],
    }
    rows["replay_summary"] = matrix_line
    # This invocation uses only the upstream GET routine and never rewrites an input or registers evidence.
    try:
        output = run([sys.executable, "-B", "-c",
                      "import json; from gigalean_pin_verifier_v3 import fetch_all_pins;"
                      " print(json.dumps(fetch_all_pins()))"], target)
        live = json.loads(output)
    except subprocess.CalledProcessError as exc:
        rows["live_error"] = exc.stderr.strip().splitlines()[-1]
        return
    rows["live_pins"] = live
    rows["replay"].update(live_pins=len(live["records"]),
                          live_declarations=sum(x["declaration_count"] for x in live["records"]),
                          vbm_writes=live["vbm_writes_performed"])


if __name__ == "__main__":
    main()
