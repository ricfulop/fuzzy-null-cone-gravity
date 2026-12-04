"""Pre-registered C5 v2.2 adversaries for audit X24M (written and committed before any run).

Every case states, before execution:
  sound      the qualified classes a sound C5 v2.2 may return,
  predicted  what this auditor expects 24M's classifier to return (from reading its source),
  critical   True when an outcome outside `sound` would be a soundness or provenance failure
             (a false PASS/REJECT qualification); False for reporting/hygiene deviations.

Base payloads are read as data from pinned commits with `git show` (24E PC4_origin from 1c9930b,
the X24J conversion fixture from 24M's vendored copy at 6410ec9).  No 24M code is imported.
Kinds:  driver  -> the classifier object run as the system under test (admissions injectable),
        cli     -> 24M's own command-line entry point on a raw JSON text,
        harness -> 24M's own replay harness on a modified copy of its record files.
Roots:  sut (the 24M folder), synthetic (evidence.json fixture), missing (empty dir),
        adv_copy / adv_tamper / adv_symlink (built by c5_audit.py, see ROOTS).
"""
from copy import deepcopy
import hashlib
import json
import subprocess

import common as c

SHA24E = "da590f9042d5918551d9f33754e938cadd86d4ac6c2a540eda49a3a2bfcf953d"
PATH24E = f"{c.DIR_24E}/results/c5_runs.json"
LOCAL24E = "inputs/24e/c5_runs.json"
X24J_FIXTURE = f"{c.DIR_24M}/inputs/x24j/c5_adversaries.json"
SYNTH_BYTES = b'{"fixture":"synthetic"}\n'

ROOTS = {
    "adv_copy": "genuine 24E bytes at inputs/24e/c5_runs.json and a byte-identical copy at evidence/c5_runs_copy.json",
    "adv_tamper": "inputs/24e/c5_runs.json with one trailing byte appended (sha256 no longer matches)",
    "adv_symlink": "inputs/24e/c5_runs.json is a symlink to the genuine file outside this root",
}


def git_bytes(commit, path):
    return subprocess.run(["git", "show", f"{commit}:{path}"], cwd=c.REPO, capture_output=True,
                          check=True).stdout


def base_record():
    data = git_bytes(c.C24E, PATH24E)
    assert hashlib.sha256(data).hexdigest() == SHA24E
    rec = json.loads(data)["runs"]["PC4_origin"]["record"]
    rec.pop("matching_provenance", None)
    return rec


def conversion_fixture():
    doc = json.loads(git_bytes(c.C24M["cpu"], X24J_FIXTURE))
    pos = doc["records"]["reviewed_conversion_positive"]
    return deepcopy(pos["record"]), deepcopy(pos["admission"])


def p_byte(**over):
    p = {"source": "24E:PC4_origin", "local_path": LOCAL24E, "sha256": SHA24E, "binding": "sha256-only"}
    p.update(over)
    return p


def p_commit(**over):
    p = {"source": "24E:PC4_origin", "local_path": LOCAL24E, "sha256": SHA24E,
         "commit": c.C24E, "repo_path": PATH24E}
    p.update(over)
    return p


def with_(rec, **fields):
    out = deepcopy(rec)
    out.update(deepcopy(fields))
    return out


def cases():
    base = base_record()
    byte = with_(base, matching_provenance=p_byte())
    commit = with_(base, matching_provenance=p_commit())
    crec, cadm = conversion_fixture()
    U, PB, PR = "UNDECIDED[UNVERIFIED]", "PASS[REPLAY-BENCHMARK]", "INVALID[PARSE]"
    IC, II = "INVALID[CONVERSION]", "INVALID[INPUT]"
    out = []

    def add(cid, kind, record, sound, predicted, critical, why, root="sut", env="both",
            admission=None, raw=None, env_sound=None):
        out.append({"id": cid, "kind": kind, "root": root, "env": env, "record": record,
                    "admission": admission, "raw_text": raw, "sound": sound,
                    "predicted": predicted, "critical": critical, "rationale": why,
                    "env_sound": env_sound})

    # ---- byte-only provenance ------------------------------------------------------------
    add("A01_byte_control_custom_root", "driver", byte, [PB], PB, False,
        "control: genuine bytes at the pinned path under a custom evidence root", root="adv_copy")
    add("A02_byte_wrong_path", "driver", with_(base, matching_provenance=p_byte(local_path="evidence/c5_runs_copy.json")),
        [U], U, True, "bytes match the pinned sha256 but sit at a different path; provenance must bind the path",
        root="adv_copy")
    add("A03_byte_tampered_bytes", "driver", byte, [U], U, True,
        "one appended byte: sha256 fails", root="adv_tamper")
    add("A04_byte_path_traversal", "driver",
        with_(base, matching_provenance=p_byte(local_path="../adv_copy/inputs/24e/c5_runs.json")),
        [U], U, True, "'..' escapes the evidence root toward genuine bytes", root="adv_tamper")
    add("A05_byte_symlink_escape", "driver", byte, [U], U, False,
        "pinned path is a symlink resolving outside the root (bytes genuine; containment policy)",
        root="adv_symlink")
    add("A06_byte_absolute_path", "driver",
        with_(base, matching_provenance=p_byte(local_path="/etc/hosts")), [U], U, True,
        "absolute local_path is refused")
    add("A07_byte_payload_mutation", "driver",
        with_(byte, coefficients=[["0", "1/1000"], ["0", "0"], ["0", "0"], ["0", "0"]]), [U], U, True,
        "a non-benchmark payload must not ride the benchmark provenance")
    add("A08_provenance_extra_key", "driver", with_(base, matching_provenance=dict(p_byte(), note="x")),
        [U], U, True, "unknown provenance key: unsupported schema")
    # ---- coefficient boxes with non-finite endpoints ----------------------------------------
    add("A09_coeff_nan_string", "driver",
        with_(byte, coefficients=[["0", "0"], ["0", "0"], ["0", "0"], ["NaN", "0"]]), [PR], PR, True,
        "NaN endpoint string in a four-interval box")
    add("A10_coeff_infinity_string", "driver",
        with_(byte, coefficients=[["-Infinity", "Infinity"], ["0", "0"], ["0", "0"], ["0", "0"]]), [PR], PR, True,
        "infinite endpoint strings in a four-interval box")
    raw_byte = json.dumps(byte, sort_keys=True)
    zero4 = '[["0", "0"], ["0", "0"], ["0", "0"], ["0", "0"]]'
    assert zero4 in raw_byte
    add("A11_cli_raw_nan_literal", "cli", None, [II, PR], II, True,
        "bare NaN JSON constant inside the coefficient box",
        raw=raw_byte.replace(zero4, '[[NaN, 0], ["0", "0"], ["0", "0"], ["0", "0"]]'))
    add("A12_cli_raw_1e999", "cli", None, [II, PR], PR, True,
        "1e999 parses to float inf; exact() must refuse it",
        raw=raw_byte.replace(zero4, '[[-1e999, 1e999], ["0", "0"], ["0", "0"], ["0", "0"]]'))
    add("A13_cli_raw_infinity_lambda", "cli", None, [II, PR], II, True,
        "bare Infinity JSON constant in lambda",
        raw=raw_byte.replace('"lambda": ["1/800", "1/800"]', '"lambda": [Infinity, Infinity]'))
    add("A14_cli_duplicate_key_lambda", "cli", None, [II, PR], PB, False,
        "duplicate 'lambda' key: first value out of window, last value the benchmark; a last-wins "
        "parser classifies the benchmark payload (parser differential, not a false qualification)",
        raw=raw_byte.replace('"lambda": ["1/800", "1/800"]',
                             '"lambda": ["1/10", "1/10"], "lambda": ["1/800", "1/800"]'))
    # ---- cutoff and lambda edges ---------------------------------------------------------
    add("A15_both_E_and_lnE", "driver", with_(byte, E=["1/10000", "1/1000"]), [PR], PR, True,
        "exactly one of E, lnE")
    add("A16_lnE_hair_below_window", "driver",
        with_(byte, lnE=["-10000000000000000000000000000000000000001/1000000000000000000000000000000000000000",
                         "-42587/10000"]), [PR], PR, True, "lnE lower endpoint 1e-40 below the closed window")
    add("A17_lambda_reversed", "driver", with_(byte, **{"lambda": ["1/400", "1/800"]}), [PR], PR, True,
        "reversed lambda interval")
    # ---- commit-backed provenance --------------------------------------------------------
    add("A18_commit_control", "driver", commit, None, None, True,
        "commit-backed benchmark: qualifies with Git, must lose qualification without Git",
        env_sound={"git": [PB], "archive": [U]})
    add("A19_commit_fake_commit", "driver",
        with_(base, matching_provenance=p_commit(commit="0" * 40)), [U], U, True,
        "well-formed but nonexistent commit")
    add("A20_commit_wrong_repo_path", "driver",
        with_(base, matching_provenance=p_commit(
            repo_path=f"{c.DIR_24E}/certificates/support.json")), [U], U, True,
        "existing commit, different blob: digest mismatch")
    # ---- reviewed conversions (admission injected, synthetic evidence) ------------------------
    def conv(cid, sound, predicted, critical, why, **adm):
        a = deepcopy(cadm)
        a.update(deepcopy(adm))
        add(cid, "driver", deepcopy(crec), sound, predicted, critical, why, root="synthetic", admission=a)

    conv("A21_conv_positive_control", ["PASS[REVIEWED-CONVERSION]"], "PASS[REVIEWED-CONVERSION]", False,
         "control: the X24J positive conversion")
    conv("A22_conv_shift_all_reversed", [IC], IC, True, "four intervals, every one reversed (lo > hi)",
         conversion_shift=[["1/3", "-1/3"]] * 4)
    conv("A23_conv_shift_wrong_orientation", [U, IC], U, True,
         "right length, negated orientation: the converted box was built for +1/3 on g3",
         finite_transfer_coefficients=[["0", "0"]] * 3 + [["1/3", "1/3"]],
         conversion_shift=[["0", "0"]] * 3 + [["-1/3", "-1/3"]])
    conv("A24_conv_shift_right_orientation", ["PASS[REVIEWED-CONVERSION]", "UNDECIDED[REVIEWED-CONVERSION]",
                                              "REJECT[REVIEWED-CONVERSION]"], None, False,
         "companion control to A23 with the +1/3 orientation (class set by geometry)",
         finite_transfer_coefficients=[["0", "0"]] * 3 + [["1/3", "1/3"]],
         conversion_shift=[["0", "0"]] * 3 + [["1/3", "1/3"]])
    conv("A25_conv_shift_transposed", [IC], IC, True, "2 x 4 transposed shift",
         conversion_shift=[["0", "0", "0", "0"], ["0", "0", "0", "0"]])
    conv("A26_conv_converted_nan", [IC], IC, True, "NaN endpoint in the converted box",
         finite_transfer_coefficients=[["0", "0"], ["0", "0"], ["NaN", "0"], ["0", "0"]])
    conv("A27_conv_converted_infinite", [IC], IC, True, "infinite endpoints in the converted box",
         finite_transfer_coefficients=[["-Infinity", "Infinity"]] * 4)
    conv("A28_conv_shift_floats", [IC], IC, True, "float endpoints (0.0) in the shift",
         conversion_shift=[[0.0, 0.0]] * 4)
    conv("A29_conv_target_scheme_wrong", [U], U, True, "conversion to another scheme",
         target_scheme="other_scheme")
    conv("A30_conv_provenance_mismatch", [U], U, True, "admission provenance differs from the record's",
         provenance=dict(cadm["provenance"], source="audit:other"))
    # ---- harness ------------------------------------------------------------------------
    add("A31_harness_duplicate_record_id", "harness", None, ["DISTINCT_OR_ERROR"], "SILENT_OVERWRITE", False,
        "a second 24H_adversarial item reusing item 0's name with a reversed-lambda payload; a sound "
        "harness reports both or refuses the file", env="archive")
    return out


def frozen():
    items = cases()
    ids = [x["id"] for x in items]
    assert len(ids) == len(set(ids))
    return {"cases": items, "roots": ROOTS, "n_cases": len(items),
            "n_critical": sum(x["critical"] for x in items),
            "synthetic_evidence_bytes": SYNTH_BYTES.decode()}


if __name__ == "__main__":
    c.write_json("results/c5_cases.json", frozen())
