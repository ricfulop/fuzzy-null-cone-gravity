"""Check E-Matrix AMD-06's raw gravity-JSON contract (#1193, #1194, #1292) at dad8b62d.

Read-only. The classifier is read from git at COMMIT, hashed against CLASSIFIER_SHA256, and
executed from those bytes. Each case is one JSON text, checked in two modes:

  default   classify_short_range_gravity_json(text): the three evidence fields are required.
  opt-in    the same call with allow_prematched_fixture_defaults=True: absent fields take the
            pre-AMD-06 defaults (matched True, the Lee construction, harmonics True).

A full-evidence calcite case must also equal the production outcome: the exact Decimal inputs
fed to classify_short_range_gravity with matched, construction and harmonics fixed, as the
matrix's replays use. The counts follow voxel's #1395: 7 omitted-field subsets and 3
explicit-null controls.

Usage: python3 -I -B verify_amd06_raw_contract.py [--commit <sha>] [--classifier-sha <sha>]
Exit 0 when every case and the two constants match.
"""

from __future__ import annotations

import hashlib
import itertools
import json
import subprocess
import sys
import types
from decimal import Decimal
from pathlib import Path

sys.dont_write_bytecode = True

LANE = Path(__file__).resolve().parent
COMMIT = "dad8b62d"
MATRIX = "exploratory/wave25_E_link4_inverse_filter_matrix"
CLASSIFIER = f"{MATRIX}/classifier.py"
CLASSIFIER_SHA256 = "e8ba7b61faa771604b40e1cb80de76cb6a53dd4fcefa4e1a2e9a901ab3dc88e7"

CONTRACT_KEYS = {
    "model",
    "alpha",
    "range_um",
    "lambda_um",
    "matched_single_yukawa",
    "construction",
    "harmonics_complete",
}
LEE_CONSTRUCTION = "abs_alpha+gaussian_window_2sigma"
EXCLUDED = "EXCLUDED"
OPEN = "OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW"
UNRESOLVED = "UNRESOLVED"
TEMPLATE = "TEMPLATE_CHECK_REQUIRED"
RAISES = "RAISES"

# (id, alpha, range_um, legacy outcome once the evidence fields are present). The AMD-04 probe boxes.
CALCITE_BOXES = (
    ("control_alpha_1_lambda_50", ("1", "1"), ("50", "50"), EXCLUDED),
    (
        "calcite_alpha_just_below_1_at_50um",
        ("0.999999999999999999999", "0.999999999999999999999"),
        ("50", "50"),
        OPEN,
    ),
    (
        "calcite_lambda_just_above_100_at_alpha_1",
        ("1", "1"),
        ("50", "100.0000000000000000001"),
        UNRESOLVED,
    ),
)
CONTROL_ALPHA = ("1", "1")
CONTROL_RANGE = ("50", "50")


def git_show(commit, path):
    return subprocess.run(
        ["git", "-C", str(LANE), "show", f"{commit}:{path}"],
        check=True,
        capture_output=True,
    ).stdout


def load_classifier():
    source = git_show(COMMIT, CLASSIFIER)
    if hashlib.sha256(source).hexdigest() != CLASSIFIER_SHA256:
        raise ValueError(f"{COMMIT}:{CLASSIFIER} differs from the pinned version")
    name = f"amd06_classifier_{COMMIT}"
    module = types.ModuleType(name)
    module.__file__ = f"{COMMIT}:{CLASSIFIER}"
    sys.modules[name] = module
    exec(compile(source, module.__file__, "exec"), module.__dict__)
    return module


def full_evidence(module):
    """The three explicit evidence fields, as (key, JSON literal) pairs."""
    return [
        ("matched_single_yukawa", "true"),
        ("construction", json.dumps(module.LEE_CONSTRUCTION_ID)),
        ("harmonics_complete", "true"),
    ]


def box_text(alpha, lam, evidence=(), model="single_yukawa"):
    """Raw JSON text for one box. Numbers are written as given, so decimal digits reach the parser."""
    fields = [
        f'"model": {json.dumps(model)}',
        f'"alpha": [{alpha[0]}, {alpha[1]}]',
        f'"range_um": [{lam[0]}, {lam[1]}]',
    ]
    fields += [f'"{key}": {literal}' for key, literal in evidence]
    return "{" + ", ".join(fields) + "}"


def raw(module, text, *, optin):
    try:
        return module.classify_short_range_gravity_json(
            text, allow_prematched_fixture_defaults=optin
        )["status"]
    except ValueError:
        return RAISES


def production(module, alpha, lam):
    """The matrix's replay convention: exact Decimal inputs, matched, Lee construction, harmonics fixed."""
    a_lo, a_hi = (Decimal(x) for x in alpha)
    l_lo, l_hi = (Decimal(x) for x in lam)
    return module.classify_short_range_gravity(
        a_lo, a_hi, l_lo, l_hi, True, module.LEE_CONSTRUCTION_ID, True
    )["status"]


def cases(module):
    full = full_evidence(module)
    out = []
    for cid, alpha, lam, legacy in CALCITE_BOXES:
        out.append(
            {"id": f"minimal_{cid}", "text": box_text(alpha, lam), "default": TEMPLATE, "optin": legacy}
        )
        out.append(
            {
                "id": f"explicit_{cid}",
                "text": box_text(alpha, lam, full),
                "default": legacy,
                "optin": legacy,
                "prod": (alpha, lam),
            }
        )
    for r in (1, 2, 3):
        for omitted in itertools.combinations(range(3), r):
            kept = [full[i] for i in range(3) if i not in omitted]
            name = "+".join(full[i][0] for i in omitted)
            out.append(
                {
                    "id": f"omit_{name}",
                    "text": box_text(CONTROL_ALPHA, CONTROL_RANGE, kept),
                    "default": TEMPLATE,
                    "optin": EXCLUDED,
                }
            )
    for i in range(3):
        nulled = [(key, "null") if j == i else (key, literal) for j, (key, literal) in enumerate(full)]
        out.append(
            {
                "id": f"null_{full[i][0]}",
                "text": box_text(CONTROL_ALPHA, CONTROL_RANGE, nulled),
                "default": TEMPLATE,
                "optin": TEMPLATE,
            }
        )
    invalid = {
        "invalid_matched_string": [("matched_single_yukawa", '"true"'), full[1], full[2]],
        "invalid_construction_other": [full[0], ("construction", '"abs_alpha_only"'), full[2]],
        "invalid_harmonics_int": [full[0], full[1], ("harmonics_complete", "1")],
    }
    for name, evidence in invalid.items():
        out.append(
            {
                "id": name,
                "text": box_text(CONTROL_ALPHA, CONTROL_RANGE, evidence),
                "default": TEMPLATE,
                "optin": TEMPLATE,
            }
        )
    out.append(
        {
            "id": "signed_alpha_full_evidence",
            "text": box_text(("-5", "-5"), CONTROL_RANGE, full),
            "default": TEMPLATE,
            "optin": TEMPLATE,
        }
    )
    out.append(
        {
            "id": "non_single_model_full_evidence",
            "text": box_text(CONTROL_ALPHA, CONTROL_RANGE, full, model="flat_circle_full_tower"),
            "default": TEMPLATE,
            "optin": TEMPLATE,
        }
    )
    out.append(
        {
            "id": "unknown_key",
            "text": box_text(CONTROL_ALPHA, CONTROL_RANGE, full + [("lee_extra", "1")]),
            "default": RAISES,
            "optin": RAISES,
        }
    )
    return out


def check(module, case):
    got_default = raw(module, case["text"], optin=False)
    got_optin = raw(module, case["text"], optin=True)
    prod = production(module, *case["prod"]) if "prod" in case else None
    ok = got_default == case["default"] and got_optin == case["optin"]
    if prod is not None:
        ok = ok and prod == got_default
    return {
        "id": case["id"],
        "default": got_default,
        "optin": got_optin,
        "prod": prod,
        "want": (case["default"], case["optin"]),
        "ok": ok,
    }


def constants_ok(module):
    return (
        module.LEE_CONSTRUCTION_ID == LEE_CONSTRUCTION
        and set(module.ALLOWED_GRAVITY_JSON_KEYS) == CONTRACT_KEYS
    )


def _apply_args(argv):
    global COMMIT, CLASSIFIER_SHA256
    if "--commit" in argv:
        COMMIT = argv[argv.index("--commit") + 1]
    if "--classifier-sha" in argv:
        CLASSIFIER_SHA256 = argv[argv.index("--classifier-sha") + 1]


def main():
    _apply_args(sys.argv[1:])
    module = load_classifier()
    consts = constants_ok(module)
    print(
        f"classifier {COMMIT}: LEE_CONSTRUCTION_ID={module.LEE_CONSTRUCTION_ID!r}; "
        f"ALLOWED_GRAVITY_JSON_KEYS is the seven contract keys: "
        f"{set(module.ALLOWED_GRAVITY_JSON_KEYS) == CONTRACT_KEYS}"
    )
    print(f"{'case':44s} {'default (want)':52s} {'opt-in (want)':52s} prod ok")
    rows = [check(module, c) for c in cases(module)]
    for r in rows:
        prod = "-" if r["prod"] is None else ("yes" if r["prod"] == r["default"] else r["prod"])
        default = f"{r['default']} ({r['want'][0]})"
        optin = f"{r['optin']} ({r['want'][1]})"
        print(f"{r['id']:44s} {default:52s} {optin:52s} {prod:4s} {'yes' if r['ok'] else 'NO'}")
    passed = sum(r["ok"] for r in rows)
    all_ok = consts and passed == len(rows)
    print(f"{passed}/{len(rows)} cases match their expectation; constants: {consts}")
    if all_ok:
        print(f"AMD-06 RAW CONTRACT CHECKS PASS at {COMMIT}: {passed}/{len(rows)}.")
    else:
        print(f"AMD-06 RAW CONTRACT CHECKS DO NOT ALL PASS at {COMMIT} (see rows above).")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
