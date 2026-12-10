"""Verify DGX admission, snapshot, chunk digests and scientific result parity."""
from argparse import ArgumentParser
from io import BytesIO
from itertools import product
import json
import math
from pathlib import Path
import re
import subprocess
import tarfile
from zlib import decompressobj

from make_snapshot import DEPENDENCIES
from spark_replay import STAGES
from toe_unified_verify import REPO, RESULTS, blob, json_file
from verdict import DESIGN, close, digest, finite_tree, parse, read_sources, require

SLIM = DESIGN["forbidden_ancestors"][-1]
LANE = "exploratory/wave52_toe_unified_verifier"
ACCEPTED_RECEIPT = {
    "run":"fd515cd9-35e7-416e-8e0e-2db87cf0ec7f",
    "experiment_slug":"w52-unified-verifier-spark-recovery",
    "experiment_id":"b0d271a5-33c6-4897-abc6-00ab2e2a6f6b",
    "commit":"11af4d35fcdc80dfcb895ef47b48859f6d898b84",
}
TRANSPORT_SHA256 = "41feae5546af32cc54793e7226afaaa7cb0f0b516ca92fd86e28ae2033b053c0"
REPLAY_KEYS = ("run", "experiment", "commit", "host", "architecture", "paid_usd", "bundle_sha256")


def decode(transport):
    chunks = {key: {} for key in STAGES}
    admission, ledger = [], []
    for line in transport:
        if line.startswith("W52_ADMISSION "):
            admission.append(parse(line.split(" ", 1)[1]))
        elif line.startswith("W52_LEDGER "):
            ledger.append(parse(line.split(" ", 1)[1]))
        elif line.startswith("W52_DATA "):
            _, stage, ordinal, sha, fragment = line.split()
            index = int(ordinal)
            require(digest(fragment.encode()) == sha, f"Spark {stage} chunk {index}")
            require(index not in chunks[stage], "duplicate Spark chunk")
            chunks[stage][index] = fragment
        else:
            raise ValueError("unexpected Spark transport line")
    require(len(admission) == len(ledger) == 1 and transport[0].startswith("W52_ADMISSION ")
            and transport[-1].startswith("W52_LEDGER "), "Spark ledger framing")
    start, end = admission[0], ledger[0]
    require(set(end["packets"]) == set(STAGES) and all(start[k] == end[k] for k in REPLAY_KEYS),
            "Spark stage or identity drift")
    require(end["wall_s"] > 0, "Spark elapsed time")
    records = {}
    for stage, item in end["packets"].items():
        parts = chunks[stage]
        require(sorted(parts) == list(range(item["chunks"])) and item["chunks"] > 0, "Spark chunk coverage")
        stream = decompressobj()
        raw = stream.decompress(bytes.fromhex("".join(parts[i] for i in range(len(parts)))), 2_000_000)
        require(stream.eof and not stream.unused_data and not stream.unconsumed_tail and
                len(raw) == item["bytes"] and digest(raw) == item["sha256"], f"Spark {stage} payload digest")
        records[stage] = parse(raw)
    return end, records


def snapshot(ledger, repo, size):
    commit = ledger["commit"]
    require(re.fullmatch(r"[a-f0-9]{40}", commit) and
            re.fullmatch(r"[a-f0-9-]{36}", ledger["run"])
            and re.fullmatch(r"[a-z0-9-]+", ledger["experiment"]), "Spark identity syntax")
    require(type(size) is int and 0 < size < DESIGN["spark"]["max_archive_gzip_bytes_exclusive"],
            "Spark gzip size")
    for rev in (commit, SLIM):
        if subprocess.run(["git", "cat-file", "-e", f"{rev}^{{commit}}"], cwd=repo,
                          stderr=subprocess.DEVNULL).returncode != 0:
            # The pinned receipt and transport remain mandatory in validate_saved.
            return
    actual = subprocess.check_output(["git", "rev-list", "--parents", "-n", "1", commit], cwd=repo).decode().split()
    require(actual == [commit, SLIM], "Spark slim parent")
    paths = subprocess.check_output(["git", "diff", "--name-only", SLIM, commit], cwd=repo).decode().splitlines()
    require(set(paths) == {f"{LANE}/{p}" for p in ("inputs.tar.gz", "scientific_replay.py",
                                                 "spark_replay.py", "spark_run.sh")}, "Spark branch scope")
    content = blob(commit, LANE + "/inputs.tar.gz", repo)
    require(digest(content) == ledger["bundle_sha256"], "Spark input bundle digest")
    expected_paths = {f"exploratory/{lane}/{name}" for lane, files in DEPENDENCIES.items() for name in files}
    with tarfile.open(fileobj=BytesIO(content), mode="r:gz") as tar:
        files = [item for item in tar.getmembers() if item.isfile()]
        require(len(files) == len(expected_paths) and {item.name for item in files} == expected_paths,
                "Spark bundle coverage")
        for item in files:
            require(tar.extractfile(item).read() == blob(DESIGN["baseline"], item.name, repo),
                    f"Spark upstream blob differs: {item.name}")
    archive = subprocess.check_output(["git", "archive", commit], cwd=repo)
    actual_size = len(subprocess.run(["gzip", "-9"], input=archive, capture_output=True, check=True).stdout)
    require(actual_size == size, "Spark gzip size")


def science(payload, sources):
    finite_tree(payload)
    evidence = sources["desert"]
    des = payload["desert"]
    xy = {(r["ratio"], tuple(r["offsets"])) for r in des}
    expected = set(product((1,12), [(0,0,0), *product((-3,3),repeat=3)]))
    require(len(des) == len(xy) == len(expected) and xy == expected, "Spark desert grid coverage")
    for row in des:
        ratio = row["ratio"]
        archive = (sources["desert_boxes"]["3"] if ratio == 12 else
                   evidence["rge"]["controls"]["degenerate_rQD1_cube"])
        prior = next(r for r in archive if r["offsets"] == row["offsets"])
        for key in ("M_U","M_D","M_Q","min_lambda_H"):
            close(row[key], prior[key], "Spark desert comparison", rel=5e-7)
        require((row["M_U"] > 1.11e16) == (ratio == 12), "Spark r_QD control")
    off, = payload["offshell"]
    a = sources["audit_kinetics"]["RIS_crossed_CP_normalized"]
    close(off["sin_delta_fit"], a["sin_delta_fit"], "Spark CP-normalized phase", rel=2e-5)
    for key in ("T_dec_GeV","Delta_N_eff_FD"):
        close(off["three_gen"][key], a["three_gen"][key], "Spark CP-normalized " + key, rel=2e-5)

    horizon = sources["horizon"]
    eft = evidence["eft"]
    cinf = sources["cinf_eft"]
    groups = {"desert_1x": eft["live_scores"], "desert_2x": eft["live_scores_2x"], "negative": eft["controls"],
              "horizon":[u for r in horizon["h3"]["gate"]["rungs"] for u in r["units"].values()],
              "cinf":[u for r in cinf["admissible_rungs"] + cinf["rejected_rungs"] for u in r["units"].values()]}
    actual = {(r["family"],r["index"]):r for r in payload["amd"]}
    require(len(actual) == len(payload["amd"]) == sum(map(len,groups.values())), "Spark AMD-01 coverage")
    for family, group in groups.items():
        for i, old in enumerate(group):
            row = actual[family,i]
            require(row["status"] == old.get("native_status", old["status"]), "Spark AMD-01 classification")
            margin = old.get("coupled_margin",old.get("min_coupled_margin"))
            if margin is not None:
                close(row["coupled_margin"], margin, "Spark AMD-01 coupled margin", rel=2e-9, absolute=1e-8)

    h, = payload["horizon"]
    require(h["exact_psd_blocks"] == 50 and h["determinant"] == "1/72", "Spark KLT")
    prior = sources["desert_card"]["uv_spectrum"]
    for key, model in (("W48","W48"),("Cinf","Cinf")):
        value = prior["Lambda_sp_"+model]
        close(h["calibration"][key+"_W411_GeV"], value, "Spark W411 calibration")
        close(h["calibration"][key+"_W292_GeV"], value*math.sqrt(411/292), "Spark W292 calibration")
    close(h["counting"]["gc_mc_slopes"][0], -1.500005, "Spark area logarithm", rel=1e-6)
    for old, new in zip(horizon["h1"]["rotation"],h["rotation"],strict=True):
        require(old["A"] == new["A"] and new["level_k"] == new["A"]//4, "Spark area k(A)")
        for key in ("comm_defect","adapted_intertwiner_defect","closed_form_defect","leakage"):
            close(old[key],new[key],"Spark compact defect replay")

    roots = {float(k): v["root_gev_250"] for k,v in sources["e1"]["species"]["horizons"].items()}
    roots.update({r["result"]["alpha"]:r["result"]["roots"][-1]["root"] for r in sources["species_roots"]["rows"]})
    actual_roots = {r["alpha"]:r["roots"][-1]["root"] for r in payload["species"]}
    require(len(actual_roots) == len(payload["species"]) == len(roots) and set(roots)==set(actual_roots),
            "Spark A13 horizon coverage")
    for alpha, root in actual_roots.items():
        # At the small horizons the extended audit uses different truncations.
        close(root, roots[alpha], f"Spark species root {alpha}", rel=.04 if alpha < 100.5 else 5e-8)


def validate_saved(saved, sources, repo):
    end, data = decode(saved["transport"])
    recorded = saved["admission_record"]
    transport_sha = digest(("\n".join(saved["transport"])+"\n").encode())
    require(recorded == ACCEPTED_RECEIPT and transport_sha == TRANSPORT_SHA256, "pinned Wave 52 transport")
    require(all(end[key] == recorded[key] for key in ("run","commit"))
            and end["experiment"] == recorded["experiment_slug"]
            and re.fullmatch(r"[a-f0-9-]{36}", recorded["experiment_id"]), "tracked Spark identity")
    spec = DESIGN["spark"]
    require(all(end[key] == spec[key] for key in ("host","architecture","paid_usd")), "Spark host or spend")
    snapshot(end, repo, saved["archive_gzip_bytes"])
    science(data,sources)
    return {"ledger": end | {"archive_gzip_bytes":saved["archive_gzip_bytes"],
                             "experiment_id":recorded["experiment_id"],
                             "transport_sha256": transport_sha},
            "payload": data}


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("log",type=Path)
    p.add_argument("run")
    p.add_argument("experiment_id")
    p.add_argument("experiment_slug")
    p.add_argument("commit")
    p.add_argument("archive_gzip_bytes",type=int)
    args = p.parse_args()
    lines = [line for line in args.log.read_text().splitlines() if line.startswith(("W52_ADMISSION ", "W52_DATA ", "W52_LEDGER "))]
    saved = {"transport": lines, "archive_gzip_bytes": args.archive_gzip_bytes,
             "admission_record": {"run":args.run,"experiment_id":args.experiment_id,
                                  "experiment_slug":args.experiment_slug,"commit":args.commit}}
    actual = validate_saved(saved,read_sources(REPO),REPO)
    json_file(RESULTS/"spark_replay.json",saved,False)
    print(json.dumps(actual["ledger"],indent=2,sort_keys=True))
