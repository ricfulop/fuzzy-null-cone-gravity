"""Read-only, content-bound predecessor and Task-0 checks."""
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import subprocess

from verdict import DESIGN

TRACK = Path(__file__).resolve().parent
REPO = TRACK.parents[1]
FREEZE = "8a30166817718602b6ab318b2cc8f4496d87695e"
TASK0 = {
    "design_gate.json": "6ff5a0814dc173f35450682098dd1e3a8a56906a24a0a9c8959709556465b147",
    "verdict.py": "30378045e03a2368fc574bd03e61a5a23b8d8fcf3281ec2c8ad82cba17953af9",
    "test_gate.py": "8401e462aa7febfb8890d9926176829adf8901de0e18bb1c8be65dc412b85af9",
}
QUARANTINE = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a28f50eb7ae417347029945",
)
FLOOR = {
    "A5": ("wave25_A5_common_cross_channel_cert/wave25_handoff.json",
           "d81a35c921b66aaace82743821dec9759cd60ca1b36a63db781f6b2184848623"),
    "A1c": ("wave25_A1c_wgc_matrix_cert/wave25_handoff.json",
            "1dbeaafe758468649cf0e6e56ede25d84ed719f48401b9708faa235bc2898fe0"),
    "A2d": ("wave25_A2d_hh_flatspace_b4_corridor/wave25_handoff.json",
            "dcc37b5b4dedc537646a62c2f1b878b6b08362d8c3df74d77749525856dff2e8"),
    "A3g": ("wave25_A3g_hpsi_allspin_bmax_corridor/a3g_handoff.json",
            "eeb8c9ba8d9a85f1f2a26f9d511159064b34d0b546a5537c8a731c74f6789088"),
}
PREDECESSOR = {
    "report.md": "5df8839e5fd1ea0e693271224155ace9eed0195850ec3449d0a9318b0f41932d",
    "results/m1_baseline.json": "cbc6c7ee64455454343c0e420a3d73697f64a816687a9bcd819e1cd4feebd513",
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def strict_load(data):
    def pairs(items):
        out = {}
        for key, value in items:
            if key in out:
                raise ValueError(f"Duplicate JSON member {key}")
            out[key] = value
        return out

    def reject(token):
        raise ValueError(f"Invalid JSON constant {token}")

    return json.loads(data, object_pairs_hook=pairs, parse_constant=reject)


def git(*args):
    return subprocess.check_output(["git", *args], cwd=REPO)


def run():
    task0_paths = [str((TRACK/p).relative_to(REPO)) for p in TASK0]
    diff = git("diff", "--binary", FREEZE, "--", *task0_paths)
    if diff or git("rev-parse", f"{FREEZE}^").decode().strip() != DESIGN["baseline"]:
        raise ValueError("Task-0 drift or unexpected parent")
    for name, expected in TASK0.items():
        work = (TRACK/name).read_bytes()
        frozen = git("show", f"{FREEZE}:{TRACK.relative_to(REPO)}/{name}")
        if sha(work) != expected or sha(frozen) != expected:
            raise ValueError(f"Task-0 hash mismatch: {name}")
    quarantine = {
        q: subprocess.run(["git", "merge-base", "--is-ancestor", q, "HEAD"], cwd=REPO).returncode
        for q in QUARANTINE
    }
    if set(quarantine.values()) != {1}:
        raise ValueError(f"Quarantine ancestry failure: {quarantine}")
    floor, records = {}, {}
    for name, (relative, digest) in FLOOR.items():
        path = f"exploratory/{relative}"
        baseline = git("show", f'{DESIGN["baseline"]}:{path}')
        if sha(baseline) != digest or sha((REPO/path).read_bytes()) != digest:
            raise ValueError(f"Baseline digest mismatch for {name}")
        floor[name] = strict_load(baseline)
        records[name] = {"path": path, "sha256": digest}
        if floor[name]["link1_full_pass_granted"] is not False:
            raise ValueError(f"Unexpected full Link 1 grant in {name}")
    scratch = Path.home()/".local/share/openresearch/files/scratch-db17dab4"
    prior = scratch/"wave29-route3b-deformed-corner-typeii1-sewing-2026-12-06"
    # The digest records are portable. A locally available predecessor
    # must byte-match the snapshot inspected for this track.
    if prior.exists():
        for path, digest in PREDECESSOR.items():
            if sha((prior/path).read_bytes()) != digest:
                raise ValueError(f"Predecessor artifact drift: {path}")
    paper = "paper2/verification/projection_and_constraint_defects.py"
    paper_sha = "4cf44e41162895cf7cfb631ada0179efb670cd1d007eadadf372ee2dfa4478f5"
    if sha((REPO/paper).read_bytes()) != paper_sha or sha(git("show", f'{DESIGN["baseline"]}:{paper}')) != paper_sha:
        raise ValueError("Spin-2 generator digest mismatch")

    a5 = floor["A5"]["c3_common_corridor_summary"]["per_scheme_physical_GeV_inv"]
    a1 = floor["A1c"]["e3_summary"]["ir_impact_parameter_ceilings"]
    hh = floor["A2d"]["a5_c3_pending_channel_certificate"]["per_mir_scheme"]
    hp = floor["A3g"]["a5_c3_pending_channel_certificate"]["per_mir_scheme"]
    schemes = {}
    for scheme, row in a5.items():
        m = Fraction(floor["A5"]["c3_common_corridor_summary"]["common_M_primary_GeV"])
        a1_bound = a1[scheme]["b_phys_max_GeV_inv_lb"]
        a1_phys = Fraction(int(a1_bound["man"])) * Fraction(2)**a1_bound["exp"]
        exact = Fraction(row["certified_5ch_min_phys_exact"])
        hh_raw = hh[scheme]["hh_joint_b_raw_Mb_max_int"]
        hp_raw = hp[scheme]["b_raw_Mb_max_binding"]
        if not (
            row["certified_5ch_common_corridor_valid"] is True
            and a1_phys > exact
            and Fraction(row["certified_5ch_min_phys_floor"]) <= exact
            and Fraction(hh_raw)/m == Fraction(row["audited_a2d_hh_phys_exact"]) > exact
            and Fraction(hp_raw)/m == Fraction(row["audited_a3g_hpsi_phys_exact"]) > exact
            and hp[scheme]["b_tilde_max_binding"] == hp_raw + 1
        ):
            raise ValueError(f"Audited corridor mismatch: {scheme}")
        schemes[scheme] = {
            "A5_common_exact_GeV_inv": str(exact),
            "A5_common_display_floor_GeV_inv": row["certified_5ch_min_phys_floor"],
            "A5_binding_channel": row["binding_channel"],
            "A1c_lower_bound_exact_GeV_inv": str(a1_phys),
            "A2d_hh_raw_Mb": hh_raw,
            "A3g_hpsi_raw_Mb": hp_raw,
        }
    return {
        "baseline": DESIGN["baseline"], "task0_commit": FREEZE, "task0_changed_bytes": len(diff),
        "task0_sha256": TASK0, "quarantine_is_ancestor_exit_codes": quarantine,
        "audited_wave25": records, "scoped_corridor": schemes,
        "link1_global_verdict": floor["A5"]["link1_global_verdict"],
        "predecessor_sha256": PREDECESSOR, "spin2_source": {"path": paper, "sha256": paper_sha},
        "cloud_runs": 0, "remote_usd": 0,
    }
