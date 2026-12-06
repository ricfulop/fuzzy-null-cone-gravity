"""Copy verified evidence from the completed immutable local run."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from storage import OUT, TOKEN, dump


def pack(run_dir, snapshot):
    run_dir = Path(run_dir)
    run_out = run_dir / "repo" / "exploratory" / Path(__file__).parent.resolve().name / "results"
    local_path = OUT / "cpu_ledger.jsonl"
    initial = local_path.read_text().splitlines()
    canonical = (run_out / "cpu_ledger.jsonl").read_text().splitlines()
    prefix = [row for row in initial if json.loads(row)["job"] == "fixed_kernels"]
    assert canonical[:len(prefix)] == prefix
    assert not any(json.loads(row).get("stage") == "chain" for row in initial)
    for path in sorted(run_out.glob("*.npz")):
        digest = sha256(path.read_bytes()).hexdigest()
        assert any(json.loads(row).get("sha256") == digest for row in canonical)
        (OUT / path.name).write_bytes(path.read_bytes())
    summary = run_out / "chain_execution.json"
    if summary.exists():
        (OUT / summary.name).write_bytes(summary.read_bytes())
    log = (run_dir / "log").read_bytes()
    progress_prefix = b"::" + TOKEN + b"::"
    safe = log.replace(progress_prefix, b"[progress]")
    assert TOKEN not in safe.lower()
    (OUT / "run.log").write_bytes(safe)
    local_path.write_text("\n".join(canonical + initial[len(prefix):]) + "\n")
    dump(OUT / "run_identity.json", dict(local_run_id=run_dir.name, source_commit=snapshot,
                                        raw_log_sha256=sha256(log).hexdigest(),
                                        archive_log_sha256=sha256(safe).hexdigest()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("run_dir")
    parser.add_argument("snapshot")
    options = parser.parse_args()
    pack(options.run_dir, options.snapshot)
