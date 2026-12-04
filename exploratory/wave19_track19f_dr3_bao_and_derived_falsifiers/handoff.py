"""Create the handoff from the committed preregistration and inventory."""
import csv
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FREEZE = "32bc5ed9e914aef5ce9a6117e986ad224ed83d60"


def read(name):
    return json.loads((ROOT / name).read_text())


def build_handoff():
    freeze = read("dr3_preregistration.json")
    inventory = read("inventory_verdict.json")
    echo = read("echo_preregistration.json")
    names = ["dr3_preregistration.json", "release_status.json", "inventory.tsv",
             "inventory_verdict.json", "echo_preregistration.json", "Freeze.lean"]
    with (ROOT / "inventory.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    return {
        "schema": "wave19f_handoff_v1",
        "registration_commit": FREEZE,
        "registration_verdict": freeze["verdict"],
        "release_status": freeze["release_status"],
        "critical_local_two_sided_sigma": freeze["critical_local_two_sided_sigma"],
        "reference_DM_over_rd": {key: point["DM_over_rd"] for key, point in freeze["references"].items()},
        "planck_sigma": freeze["references"]["LCDM"]["sigma_planck"],
        "conditional_central_forecast": {
            route: {model: data["scenarios"]["rho_central"]["points"][model]["outcome_probabilities"]
                    for model in ("LCDM", "Union3")}
            for route, data in freeze["routes"].items()
        },
        "derived_readiness": {
            "audited_classes": len(rows),
            "ready_count": sum(row["ready"] == "yes" for row in rows),
            **inventory,
        },
        "echo": {key: echo[key] for key in ("verdict", "event", "network_snr", "strain_seconds",
                                            "secondary_veto", "data_or_echo_statistic_access")},
        "artifact_sha256": {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest() for name in names},
        "remote_spend_dollars": 0,
        "pushed": False,
        "pull_request_opened": False,
    }


def check_handoff(value):
    if value != build_handoff():
        raise AssertionError("Serialized handoff differs from its source values or artifact hashes")


if __name__ == "__main__":
    (ROOT / "wave20_handoff.json").write_text(json.dumps(build_handoff(), indent=2, allow_nan=False) + "\n")
